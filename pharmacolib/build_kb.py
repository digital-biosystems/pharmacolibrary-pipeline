#!/usr/bin/env python3
"""
build_kb.py — Populate knowledgebase/drugs/ from DrugBank, EMA, ATC, and ClinPGx sources.

For each unique drug, creates:
  knowledgebase/drugs/drug_{generic_name}/
    manifest.yaml                  - generic name, source IDs, synonyms, brands, ATC codes
    papers/                        - placeholder for literature
    sources/
      atc.yaml / atc.csv           - WHO ATC/DDD entries
      ema_medicines.yaml / .json   - EMA authorised medicines records
      ema_orphan.yaml / .json      - EMA orphan designation records
      drugbank.yaml / drugbank.xml - DrugBank pharmacological data (xml is trimmed raw element)
      clinpgx_guidelines.yaml / .json - PharmGKB guideline annotations

Deduplication priority: name slug → synonym slug → ATC code.
A post-load consolidation pass merges entries whose primary slug appears as a synonym of another.
Running the script again merges new data into existing manifests; source files are overwritten.

Usage:
  python build_kb.py [--dry-run]
"""

import argparse
import copy
import csv
import json
import re
import shutil
from datetime import datetime, timezone
from io import StringIO
from pathlib import Path
from typing import Optional
from xml.etree import ElementTree as ET

import yaml

# ── Paths ─────────────────────────────────────────────────────────────────────
from pharmacolib import paths
REPO_ROOT = paths.REPO_ROOT
DRUGBANK_XML       = paths.RAW_INPUTS / "drugbank" / "full database.xml"
EMA_MEDICINES_JSON = paths.RAW_INPUTS / "ema" / "Medicines_output_medicines_en.json"
EMA_ORPHAN_JSON    = paths.RAW_INPUTS / "ema" / "Medicines_output_orphan_designations_en.json"
ATC_CSV_DIR        = paths.INPUTS / "atc_codes" / "output"
CLINPGX_GUIDELINES = paths.RAW_INPUTS / "clinpgx" / "guidelineAnnotations"
CLINPGX_DRUGS_TSV  = paths.RAW_INPUTS / "clinpgx" / "drugs" / "drugs.tsv"
KB_DRUGS           = paths.kb_root() / "drugs"            # drugs WITH an ATC code
KB_DRUGS_NON_ATC   = paths.kb_root() / "drugs_non_atc"    # drugs WITHOUT an ATC code

DB_NS    = "http://www.drugbank.ca"
TAG_DRUG = f"{{{DB_NS}}}drug"

# DrugBank sub-elements that are bulk reference data; omitted from the XML excerpt
_DB_XML_SKIP = {
    "drug-interactions", "pathways", "reactions", "snp-effects",
    "snp-adverse-drug-reactions", "sequences", "calculated-properties",
    "experimental-properties", "external-identifiers", "external-links",
    "patents", "food-interactions", "pdb-entries",
    "targets", "enzymes", "carriers", "transporters",
}

ATC_FIELDNAMES = ["atc_code", "atc_name", "ddd", "uom", "adm_r", "note"]

ET.register_namespace("", DB_NS)  # avoid ns0: prefixes in serialised XML


# ── ATC name loader & code classifier ────────────────────────────────────────

def _load_atc_names(csv_dir: Path) -> dict[str, str]:
    """Return {atc_code: atc_name} for every level in the most recent CSV."""
    files = sorted(csv_dir.glob("*.csv"))
    if not files:
        return {}
    names: dict[str, str] = {}
    with open(files[-1], encoding="utf-8") as f:
        for row in csv.DictReader(f):
            code = row.get("atc_code", "").strip()
            name = row.get("atc_name", "").strip()
            if code and name:
                names[code] = name
    return names


_ATC_MATCH_STOPWORDS = frozenset({"and", "or", "with", "in"})


def _atc_name_matches(atc_name: str, drug_name: str) -> bool:
    """Return True when *atc_name* and *drug_name* refer to the same substance.

    Two matching strategies beyond exact equality:
    - Word-set containment: handles salt/ester suffixes ("abiraterone" ⊂
      "abiraterone acetate"), added specificity ("albumin" ⊂ "albumin human"),
      and word-order variants ("sodium edetate" ↔ "edetate sodium").
    Synonyms are NOT checked here — matching against synonyms risks accepting
    co-ingredient names that DrugBank pollutes into a drug's synonym list.
    """
    a = normalize(atc_name)
    d = normalize(drug_name)
    if a == d:
        return True
    a_words = set(a.split()) - _ATC_MATCH_STOPWORDS
    d_words = set(d.split()) - _ATC_MATCH_STOPWORDS
    return bool(a_words) and bool(d_words) and (
        a_words.issubset(d_words) or d_words.issubset(a_words)
    )


def _is_combination_atc_name(l5_name: str) -> bool:
    """True if a WHO ATC L5 name denotes a fixed-dose COMBINATION (≥2 substances).

    Combination L5 names follow recognisable patterns: "X and Y"
    ("tramadol and paracetamol"), "X, combinations" / "X, combinations with Y"
    ("paracetamol, combinations excl. psycholeptics"), or a bare "combinations".
    Single-substance names ("sulfafurazole", "enoxaparin") have none of these.
    """
    n = normalize(l5_name)
    return (" and " in n) or ("combination" in n) or (n.endswith(", comb"))


# WHO L5 names that identify NO substance. They are catch-all rows — "various" under A01AB
# (oral antiinfectives) and under V01AA (allergens) are unrelated things sharing a label — and
# 46 codes carry one of these three names. Two consequences, both wrong:
#
#   * every such code slugs to the same directory, so drug_various held six unrelated ATC
#     substances and drug_combinations held thirty-eight;
#   * the consolidation rules below absorb any drug whose name is a strict superset of an ATC
#     canonical name, so "antiinfectives combinations" was swallowed by bare "combinations".
#
# A placeholder is therefore never an identity: it cannot key a directory and cannot be a
# merge target. Names that carry a substance ("morphine, combinations") are not placeholders
# and keep merging as before.
_PLACEHOLDER_ATC_NAMES = {"various", "combinations", "various combinations"}


def placeholder_entity_name(code: str, l5_name: str, atc_names: dict) -> str:
    """A usable name for a WHO catch-all row: its PARENT class, kept unique by its own code.

    "various" and "combinations" name no substance, so 46 codes shared three names and
    collapsed into three directories. The level-4 parent does describe them — A02AA10
    "combinations" sits under "Magnesium compounds", A01AB11 "various" under "Antiinfectives
    and antiseptics for local oral treatment" — so the parent reads as the subject and the
    code keeps it unique:

        A02AA10  ->  magnesium compounds (A02AA10)
        A01AB11  ->  antiinfectives and antiseptics for local oral treatment (A01AB11)

    Falls back to the L5 name plus the code if the parent has no name on file, which keeps
    the result unique either way.
    """
    parent = (atc_names.get(code[:5]) or atc_names.get(code[:4]) or "").strip()
    base = parent or l5_name
    return f"{base.lower()} ({code})"


def _is_placeholder_atc_name(l5_name: str) -> bool:
    """True when a WHO ATC L5 name is a catch-all rather than a substance."""
    return normalize(l5_name) in _PLACEHOLDER_ATC_NAMES


def _atc_code_is_identity(l5_name: str, drug_name: str) -> bool:
    """True if an ATC L5 *code* may serve as an identity key for *drug_name* in the
    registry's dedup index — i.e. the code denotes a SINGLE substance, not a
    fixed-dose combination that merely contains *drug_name*.

    A single-substance ATC L5 code maps to exactly ONE compound, so two entries
    sharing it ARE the same substance and SHOULD merge — even when their names are
    word-disjoint synonyms (INN vs USAN, e.g. "sulfafurazole" ↔ "sulfisoxazole" both
    J01EB05). A COMBINATION code is shared by every ingredient, so it must NOT key the
    dedup index, or two different single drugs would merge (e.g. tramadol vs
    paracetamol via N02AJ13 "tramadol and paracetamol").

    *drug_name* is currently unused (the code's own L5 name decides) but kept in the
    signature for callers and future name-aware refinements. A code with no WHO L5
    name on file stays indexable (safe default — it's how EMA/ClinPGx-only entries,
    which have no WHO name, still dedup by code).
    """
    if not l5_name:
        return True
    return not _is_combination_atc_name(l5_name)


def _split_atc_codes(
    all_codes: list[str],
    generic_name: str,
    synonyms: list[str],
    atc_names: dict[str, str],
) -> tuple[list[str], list[str]]:
    """Partition ATC codes into (single-compound, combination-product) lists.

    A code is single-compound when its WHO L5 name matches the drug's generic
    name via _atc_name_matches().  Synonyms are intentionally excluded.  Codes
    absent from atc_names stay in single-compound as a safe default.

    Exception: if generic_name contains ';' or ' / ' the drug is definitionally
    a multi-component combination, so all codes go directly to combo.
    Routing to drugs/ then depends on _has_valid_atc() rather than single_atc.
    """
    if ";" in generic_name or " / " in generic_name:
        return [], sorted(set(all_codes))
    single: list[str] = []
    combo:  list[str] = []
    for code in sorted(set(all_codes)):
        l5_name = atc_names.get(code, "")
        if not l5_name or _atc_name_matches(l5_name, generic_name):
            single.append(code)
        else:
            combo.append(code)
    return single, combo


# ── Helpers ───────────────────────────────────────────────────────────────────

def tag(local: str) -> str:
    return f"{{{DB_NS}}}{local}"

def normalize(name: str) -> str:
    return re.sub(r"\s+", " ", name.lower().strip())

def to_slug(name: str, max_len: int = 100) -> str:
    s = normalize(name)
    s = re.sub(r"\s*/\s*|\s*;\s*", " ", s)   # ; and / → word separator
    s = re.sub(r"[^\w\s-]", "", s)
    s = re.sub(r"[\s-]+", "_", s)
    s = s.strip("_")
    return s[:max_len].rstrip("_")


def _has_valid_atc(generic_name: str, single_atc: list, combo_atc: list) -> bool:
    """True if the drug belongs in drugs/ (has at least one valid L5 ATC code).

    Single-compound drugs: any non-empty single_atc suffices.
    Combination drugs (';' or ' / ' in name): qualify if combo_atc has an L5 code,
    because the ATC system assigns dedicated 7-char codes to fixed-dose combinations.
    """
    if single_atc:
        return True
    if ";" in generic_name or " / " in generic_name:
        return any(len(c) == 7 for c in combo_atc)
    return False


def _atc_reason(single: list, combo: list, to_atc: bool) -> str:
    """Brief reason a drug is (or isn't) classified into drugs/ — i.e. why a
    [MOVE]/[REBALANCE] happened. *to_atc* is the NEW classification (destination)."""
    if to_atc:
        codes = single or [c for c in combo if len(c) == 7]
        return f"now has valid ATC code(s): {', '.join(codes)}" if codes else "now has a valid ATC code"
    all_codes = sorted(set(single) | set(combo))
    if not all_codes:
        return "no ATC code on file"
    return f"ATC code(s) present but not a valid single-compound/combo match: {', '.join(all_codes)}"


def _legacy_slug(name: str, max_len: int = 100) -> str:
    """Slug using the old logic (before ; / → underscore fix).

    Used only to detect stale directory names from previous builds so they can
    be merged into the correctly-named new directory.
    """
    s = normalize(name)
    s = re.sub(r"[^\w\s-]", "", s)   # ; and / are stripped, not separated
    s = re.sub(r"[\s-]+", "_", s)
    s = s.strip("_")
    return s[:max_len].rstrip("_")

def db_text(elem, local: str) -> str:
    child = elem.find(tag(local))
    return (child.text or "").strip() if child is not None else ""

def drop_empty(d: dict) -> dict:
    return {k: v for k, v in d.items() if v not in (None, "", [], {})}


# ── Release notes: brief per-drug changelog across build_kb() runs ────────────
#
# build_kb() overwrites sources/*.yaml and merges into manifest.yaml every run, so
# without this the previous state is simply gone. _append_release_note() records a
# one-line-per-change, dated entry in drug_{name}/changelog.yaml whenever a run
# actually changes something (new ATC code, root move, rename, DrugBank id change,
# new EMA/ClinPGx record) — a quick "what changed since last time" without diffing
# the whole knowledgebase.

RELEASE_NOTE_MAX_CHARS = 160  # cap each change line so changelog.yaml stays scannable


def _trim(s: str, n: int = RELEASE_NOTE_MAX_CHARS) -> str:
    return s if len(s) <= n else s[: n - 1].rstrip() + "…"


def _diff_ids(old_records: list, new_records: list, key_fn) -> tuple[set, set]:
    """(added, removed) id sets between two record lists, by key_fn."""
    old_ids = {key_fn(r) for r in old_records if key_fn(r)}
    new_ids = {key_fn(r) for r in new_records if key_fn(r)}
    return new_ids - old_ids, old_ids - new_ids


def _read_yaml_list(path: Path) -> list:
    if not path.exists():
        return []
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except yaml.YAMLError:
        return []
    return data if isinstance(data, list) else []


def _append_release_note(drug_path: Path, run_date: str, changes: list[str]) -> None:
    if not changes:
        return
    path = drug_path / "changelog.yaml"
    notes = _read_yaml_list(path)
    notes.append({"date": run_date, "changes": [_trim(c) for c in changes]})
    write_yaml(path, notes)


# ── CHANGELOG.md: run-level summary (+ per-drug detail on non-first runs) ─────

CHANGELOG_PATH = REPO_ROOT / "knowledgebase"/"CHANGELOG.md"


def _note_category(note: str) -> str:
    for prefix, label in (("renamed:", "renamed"), ("moved:", "moved"),
                          ("rebalanced:", "rebalanced"), ("merged", "merged"),
                          ("new ATC", "ATC"), ("DrugBank id", "DrugBank"),
                          ("EMA:", "EMA"), ("clinpgx:", "ClinPGx")):
        if note.startswith(prefix):
            return label
    return "other"


def _write_changelog(run_date: str, total: int, moved: int, merged: int,
                     drug_changes: dict[str, list[str]], first_run: bool) -> None:
    """Prepend a dated run summary to CHANGELOG.md. On the very first build (no
    CHANGELOG.md yet) only a one-line summary is recorded — every drug is "new", so
    a per-drug listing would just be the whole knowledgebase. On later runs, also
    list each changed drug with where the change came from (ATC/EMA/DrugBank/ClinPGx).
    """
    counts: dict[str, int] = {}
    for notes in drug_changes.values():
        for n in notes:
            cat = _note_category(n)
            counts[cat] = counts.get(cat, 0) + 1

    lines = [f"## {run_date}", ""]
    if first_run:
        lines.append(f"Initial knowledgebase build: {total} drug director{'y' if total == 1 else 'ies'} created.")
    else:
        lines.append(f"{total} drug director{'y' if total == 1 else 'ies'} processed, "
                     f"{len(drug_changes)} changed, {moved} moved, {merged} merged.")
        if counts:
            lines.append("By source: " + ", ".join(f"{v} {k}" for k, v in sorted(counts.items())) + ".")
        if drug_changes:
            lines.append("")
            lines.append("Per-drug changes:")
            for drug_name in sorted(drug_changes):
                lines.append(f"- {drug_name}: {'; '.join(drug_changes[drug_name])}")
    lines.append("")

    section = "\n".join(lines)
    if CHANGELOG_PATH.exists():
        existing = CHANGELOG_PATH.read_text(encoding="utf-8")
        if existing.startswith("# Changelog"):
            nl = existing.find("\n")
            rest = existing[nl + 1:].lstrip("\n")
            new_content = "# Changelog\n\n" + section + "\n" + rest
        else:
            new_content = "# Changelog\n\n" + section + "\n" + existing
    else:
        new_content = "# Changelog\n\n" + section + "\n"
    CHANGELOG_PATH.write_text(new_content, encoding="utf-8")


def write_yaml(path: Path, data) -> None:
    with open(path, "w", encoding="utf-8") as f:
        yaml.dump(data, f, allow_unicode=True, sort_keys=False, default_flow_style=False)

def write_json(path: Path, data) -> None:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)

def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


# ── Raw DrugBank XML excerpt ──────────────────────────────────────────────────

# DrugBank <external-identifiers> resource → manifest field. Names match the ones the TOXIN
# manifests already use (t3db writes chebi_id/pubchem_compound_id/chembl_id/inchikey at top
# level), so a drug↔toxin↔FooDB/HMDB join is a straight field comparison rather than a mapping.
_DB_EXT_ID_MAP = {
    "ChEBI": "chebi_id",
    "ChEMBL": "chembl_id",
    "ChemSpider": "chemspider_id",
    "PubChem Compound": "pubchem_compound_id",
    "PubChem Substance": "pubchem_substance_id",
    "KEGG Drug": "kegg_drug_id",
    "KEGG Compound": "kegg_compound_id",
    "RxCUI": "rxcui",
    "UniProtKB": "uniprot_id",
    "Wikipedia": "wikipedia",
    "Wikidata": "wikidata_id",
}
# <calculated-properties> kinds worth keeping: the structure keys every chemical database joins
# on. InChIKey is the strongest — it is derived from structure, so it survives naming differences
# (FooDB 'salbutamol' vs DrugBank 'albuterol') that defeat name matching.
_DB_CALC_PROPS = {"InChIKey": "inchikey", "InChI": "inchi", "SMILES": "smiles",
                  "Molecular Formula": "molecular_formula", "Molecular Weight": "molecular_weight"}


def _db_external_ids(elem) -> dict:
    """Cross-database identifiers for one DrugBank <drug>, flattened to manifest fields.

    Sampled over 3,000 real records: InChIKey 95%, PubChem Compound 95%, ChemSpider 95%,
    ChEMBL 73%, ChEBI 65%. The blocks these come from are in _DB_XML_SKIP — they stay stripped
    from the stored per-drug XML (which exists to be small); the identifiers are lifted out here
    instead, so nothing is duplicated and the join keys still land in the manifest.
    """
    out: dict = {}
    unii = db_text(elem, "unii")
    if unii:
        out["unii"] = unii
    ext = elem.find(tag("external-identifiers"))
    for e in (ext.findall(tag("external-identifier")) if ext is not None else []):
        res, ident = db_text(e, "resource"), db_text(e, "identifier")
        field = _DB_EXT_ID_MAP.get(res or "")
        if field and ident and field not in out:
            out[field] = ident
    props = elem.find(tag("calculated-properties"))
    for pr in (props.findall(tag("property")) if props is not None else []):
        kind, val = db_text(pr, "kind"), db_text(pr, "value")
        field = _DB_CALC_PROPS.get(kind or "")
        if field and val and field not in out:
            out[field] = val
    # Store the BARE InChIKey. DrugBank already emits it bare, but the toxin store (T3DB) writes
    # it prefixed — 'InChIKey=AFCG…' — and the two forms will not compare equal, which silently
    # yields zero matches on the strongest join key there is. Normalise on write so the drug side
    # is canonical whatever the source does.
    if out.get("inchikey"):
        out["inchikey"] = out["inchikey"].strip().removeprefix("InChIKey=")
    return out


def _drugbank_raw_xml(elem) -> str:
    """Return trimmed XML for one drug element (bulk reference sub-elements removed)."""
    new_elem = ET.Element(elem.tag, elem.attrib)
    for child in elem:
        local = child.tag.split("}")[-1] if "}" in child.tag else child.tag
        if local in _DB_XML_SKIP:
            continue
        if local == "products":
            prod_elem = ET.SubElement(new_elem, child.tag, child.attrib)
            for i, p in enumerate(child):
                if i >= 20:
                    break
                prod_elem.append(copy.deepcopy(p))
        else:
            new_elem.append(copy.deepcopy(child))
    return '<?xml version="1.0" encoding="UTF-8"?>\n' + ET.tostring(new_elem, encoding="unicode")


# ── Drug registry ─────────────────────────────────────────────────────────────

class DrugRegistry:
    """
    Deduplicates drugs by (in priority order):
      1. Primary name slug
      2. Synonym slug (registered after each merge)
      3. ATC code

    Call consolidate() after all sources are loaded to merge any remaining
    entries whose primary slug appears as a known synonym of another entry.
    """

    def __init__(self, atc_names: Optional[dict] = None):
        self._entries: dict[str, dict] = {}
        self._atc_idx: dict[str, str]  = {}   # atc_code   → slug
        self._syn_idx: dict[str, str]  = {}   # syn_slug   → slug
        # WHO L5 code → name; used to keep COMBINATION codes out of the dedup index
        # (see _atc_code_is_identity) so two single drugs sharing a combo code don't merge.
        self._atc_names: dict = atc_names or {}

    def _index_codes(self, generic_name: str, codes: list) -> list:
        """Subset of *codes* usable as identity keys for *generic_name* — drops
        combination codes (e.g. N02AJ13 'tramadol and paracetamol') that would
        wrongly merge distinct single compounds."""
        return [c for c in codes
                if _atc_code_is_identity(self._atc_names.get(c, ""), generic_name)]

    def _new_entry(self, generic_name: str) -> dict:
        return dict(
            generic_name=generic_name,
            synonyms=[],
            brands=[],
            atc_codes=[],
            drugbank_id=None,
            drugbank_name=None,
            molecule_type=None,
            classification=None,
            categories=[],
            external_ids=None,
            ema_product_numbers=[],
            eu_designation_numbers=[],
            pharmgkb_ids=[],
            _drugbank=None,
            _drugbank_xml=None,
            _ema_medicines=[],
            _ema_orphan=[],
            _atc=[],
            _clinpgx=[],
            _clinpgx_raw=[],
            atc_placeholder=False,
            atc_placeholder_kind=None,
        )

    def _resolve(self, generic_name: str, atc_codes: list) -> Optional[str]:
        # Priority 1: exact primary slug match (prevents wrong ATC-first merges)
        s = to_slug(generic_name)
        if s in self._entries:
            return s
        # Priority 2: synonym index
        if s in self._syn_idx:
            return self._syn_idx[s]
        # Priority 3: ATC code (single-compound codes only — never combination codes)
        for code in self._index_codes(generic_name, atc_codes):
            if code in self._atc_idx:
                return self._atc_idx[code]
        return None

    def _update_syn_idx(self, slug: str, entry: dict) -> None:
        for syn in entry["synonyms"]:
            syn_s = to_slug(syn)
            if syn_s and syn_s != slug and syn_s not in self._entries:
                self._syn_idx[syn_s] = slug

    def _merge(self, entry: dict, updates: dict) -> None:
        def add_unique(key: str, key_fn=normalize):
            seen = {key_fn(x) for x in entry[key]}
            for item in updates.get(key, []):
                k = key_fn(item)
                if k not in seen:
                    entry[key].append(item)
                    seen.add(k)

        add_unique("synonyms")
        add_unique("brands")
        add_unique("atc_codes", key_fn=str)

        for field in ("drugbank_id", "drugbank_name", "molecule_type", "classification",
                      "external_ids"):
            if updates.get(field) and not entry[field]:
                entry[field] = updates[field]
        for val in updates.get("categories", []):
            if val not in entry["categories"]:
                entry["categories"].append(val)
        for list_field in ("ema_product_numbers", "eu_designation_numbers", "pharmgkb_ids"):
            for val in updates.get(list_field, []):
                if val not in entry[list_field]:
                    entry[list_field].append(val)

        if updates.get("atc_placeholder"):
            entry["atc_placeholder"] = True
            entry["atc_placeholder_kind"] = updates.get("atc_placeholder_kind")

        if updates.get("_drugbank") and not entry["_drugbank"]:
            entry["_drugbank"] = updates["_drugbank"]
        if updates.get("_drugbank_xml") and not entry["_drugbank_xml"]:
            entry["_drugbank_xml"] = updates["_drugbank_xml"]

        entry["_ema_medicines"].extend(updates.get("_ema_medicines", []))
        entry["_ema_orphan"].extend(updates.get("_ema_orphan", []))
        entry["_atc"].extend(updates.get("_atc", []))

        # Deduplicate ClinPGx entries by guideline ID
        existing_ids = {g.get("id") for g in entry["_clinpgx"] if g.get("id")}
        for g in updates.get("_clinpgx", []):
            if g.get("id") not in existing_ids:
                entry["_clinpgx"].append(g)
                existing_ids.add(g.get("id"))
        existing_raw_ids = {d.get("guideline", {}).get("id") for d in entry["_clinpgx_raw"]}
        for d in updates.get("_clinpgx_raw", []):
            if d.get("guideline", {}).get("id") not in existing_raw_ids:
                entry["_clinpgx_raw"].append(d)
                existing_raw_ids.add(d.get("guideline", {}).get("id"))

    def add(self, generic_name: str, atc_codes: list, updates: dict) -> str:
        slug = self._resolve(generic_name, atc_codes)
        if slug is None:
            slug = to_slug(generic_name)
            if not slug:
                return ""
            base, i = slug, 2
            while slug in self._entries:
                slug = f"{base}_{i}"
                i += 1
            self._entries[slug] = self._new_entry(generic_name)

        self._merge(self._entries[slug], updates)
        self._update_syn_idx(slug, self._entries[slug])
        # Index only single-compound codes — a combination code (e.g. N02AJ13
        # 'tramadol and paracetamol') is shared by both ingredients and must not key
        # the dedup index, or the second ingredient's entry would merge into the first.
        generic = self._entries[slug]["generic_name"]
        for code in self._index_codes(generic, self._entries[slug]["atc_codes"]):
            self._atc_idx[code] = slug
        for code in self._index_codes(generic, atc_codes):
            self._atc_idx[code] = slug
        return slug

    def consolidate(self) -> int:
        """
        Merge entries whose primary slug is registered as a synonym of another entry.
        Returns the number of merges performed.
        """
        to_merge: dict[str, str] = {}  # slug_to_absorb → target_slug
        for syn_slug, target_slug in self._syn_idx.items():
            if syn_slug in self._entries and syn_slug != target_slug:
                to_merge[syn_slug] = target_slug

        merges = 0
        for absorb_slug, target_slug in to_merge.items():
            if absorb_slug not in self._entries or target_slug not in self._entries:
                continue
            absorbed = self._entries.pop(absorb_slug)
            # Treat the absorbed entry's own name as a synonym
            updates = dict(absorbed)
            updates["synonyms"] = [absorbed["generic_name"]] + absorbed["synonyms"]
            self._merge(self._entries[target_slug], updates)
            self._update_syn_idx(target_slug, self._entries[target_slug])
            for code in absorbed.get("atc_codes", []):
                self._atc_idx[code] = target_slug
            merges += 1

        return merges

    def consolidate_atc_canonical(self, atc_names: dict) -> int:
        """Merge variant entries (salt/ester forms) into their canonical ATC INN entries.

        When a drug's generic_name word-matches an ATC L5 name (e.g. 'enoxaparin sodium'
        matches 'enoxaparin') but isn't an exact match, and the canonical entry already
        exists in the registry, absorb the variant into the canonical entry.  The variant
        name becomes a synonym.  Returns the number of merges performed.
        """
        to_merge: dict[str, str] = {}  # variant_slug → canonical_slug
        for slug, entry in self._entries.items():
            generic = entry["generic_name"]
            if ";" in generic or " / " in generic:
                continue
            g_words = set(normalize(generic).split()) - _ATC_MATCH_STOPWORDS
            for code in entry.get("atc_codes", []):
                l5_name = atc_names.get(code, "")
                if not l5_name or normalize(l5_name) == normalize(generic):
                    continue
                if _is_placeholder_atc_name(l5_name):
                    continue          # "combinations" is not an identity to merge into
                a_words = set(normalize(l5_name).split()) - _ATC_MATCH_STOPWORDS
                # Same directional rule as _cleanup_variant_dirs: only absorb when
                # ATC canonical is a strict word-subset of the drug name.
                if not (a_words and a_words < g_words):
                    continue
                canonical_slug = to_slug(l5_name)
                if canonical_slug != slug and canonical_slug in self._entries:
                    to_merge[slug] = canonical_slug
                    break  # first matching code is sufficient

        merges = 0
        for variant_slug, canonical_slug in list(to_merge.items()):
            if variant_slug not in self._entries or canonical_slug not in self._entries:
                continue
            absorbed = self._entries.pop(variant_slug)
            updates = dict(absorbed)
            updates["synonyms"] = [absorbed["generic_name"]] + absorbed["synonyms"]
            self._merge(self._entries[canonical_slug], updates)
            self._update_syn_idx(canonical_slug, self._entries[canonical_slug])
            for code in absorbed.get("atc_codes", []):
                self._atc_idx[code] = canonical_slug
            merges += 1

        return merges

    def __len__(self) -> int:
        return len(self._entries)

    def items(self):
        return self._entries.items()


# ── Source loaders ────────────────────────────────────────────────────────────

def load_atc(csv_dir: Path, reg: DrugRegistry) -> None:
    files = sorted(csv_dir.glob("*.csv"))
    if not files:
        print(f"  [WARN] No CSV files in {csv_dir}")
        return
    path = files[-1]
    print(f"  ATC  : {path.name}", flush=True)
    # Needed to name a catch-all row after its parent class; every level is in this file.
    atc_names = _load_atc_names(csv_dir)
    count = 0
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            code = row.get("atc_code", "").strip()
            name = row.get("atc_name", "").strip()
            if len(code) != 7 or not name:
                continue
            if _is_placeholder_atc_name(name):
                # One entry PER CODE, named for its parent class. Feeding the bare name here
                # is what merged 46 unrelated substances into drug_various,
                # drug_combinations and drug_various_combinations.
                reg.add(placeholder_entity_name(code, name, atc_names or {}), [code],
                        {"atc_codes": [code], "_atc": [dict(row)],
                         "atc_placeholder": True, "atc_placeholder_kind": name.lower()})
                count += 1
                continue
            reg.add(name, [code], {"atc_codes": [code], "_atc": [dict(row)]})
            count += 1
    print(f"         {count} ATC substances loaded.")


def load_ema_medicines(path: Path, reg: DrugRegistry) -> None:
    print(f"  EMA  : {path.name}", flush=True)
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    count = 0
    for rec in data.get("data", []):
        inn      = (rec.get("international_non_proprietary_name_common_name") or "").strip()
        substance = (rec.get("active_substance") or "").strip()
        brand    = (rec.get("name_of_medicine") or "").strip()
        atc      = (rec.get("atc_code_human") or "").strip()
        ema_id   = (rec.get("ema_product_number") or "").strip()

        generic_name = inn or substance
        if not generic_name:
            continue

        atc_codes = [atc] if atc else []
        synonyms  = [substance] if substance and normalize(substance) != normalize(generic_name) else []
        brands    = [brand]     if brand     and normalize(brand)     != normalize(generic_name) else []

        reg.add(generic_name, atc_codes, dict(
            synonyms=synonyms,
            brands=brands,
            atc_codes=atc_codes,
            ema_product_numbers=[ema_id] if ema_id else [],
            _ema_medicines=[rec],           # keep full record for JSON output
        ))
        count += 1
    print(f"         {count} EMA medicines loaded.")


def load_ema_orphan(path: Path, reg: DrugRegistry) -> None:
    print(f"  EMA  : {path.name}", flush=True)
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    count = 0
    for rec in data.get("data", []):
        substance = (rec.get("active_substance") or "").strip()
        med_name  = (rec.get("medicine_name") or "").strip()
        eu_id     = (rec.get("eu_designation_number") or "").strip()
        if not substance:
            continue
        brands = [med_name] if med_name and normalize(med_name) != normalize(substance) else []
        reg.add(substance, [], dict(
            brands=brands,
            eu_designation_numbers=[eu_id] if eu_id else [],
            _ema_orphan=[rec],              # keep full record for JSON output
        ))
        count += 1
    print(f"         {count} EMA orphan designations loaded.")


def load_clinpgx(guidelines_dir: Path, drugs_tsv: Path, reg: DrugRegistry) -> None:
    pgkb_atc: dict[str, list] = {}
    pgkb_type: dict[str, str] = {}     # PharmGKB Type, e.g. 'Drug' | 'Drug Class' | ...
    if drugs_tsv.exists():
        csv.field_size_limit(10_000_000)
        with open(drugs_tsv, encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                pgkb_id = row.get("PharmGKB Accession Id", "").strip()
                if not pgkb_id:
                    continue
                pgkb_type[pgkb_id] = (row.get("Type") or "").strip()
                atc_raw = row.get("ATC Identifiers", "").strip()
                if atc_raw:
                    pgkb_atc[pgkb_id] = [c.strip() for c in atc_raw.split(",") if c.strip()]

    json_files = sorted(guidelines_dir.glob("*.json"))
    print(f"  ClinPGx: {len(json_files)} guideline annotation files", flush=True)
    count = 0
    n_class_skipped = 0
    for jf in json_files:
        try:
            with open(jf, encoding="utf-8") as f:
                doc = json.load(f)
        except Exception as e:
            print(f"  [WARN] {jf.name}: {e}")
            continue

        guideline = doc.get("guideline", {})
        chemicals = guideline.get("relatedChemicals", [])
        if not chemicals:
            continue

        # Compact YAML excerpt: drop verbose textMarkdown but keep summary
        excerpt = drop_empty({
            "id":                     guideline.get("id"),
            "name":                   guideline.get("name"),
            "source":                 guideline.get("source"),
            "recommendation":         guideline.get("recommendation"),
            "dosingInformation":      guideline.get("dosingInformation"),
            "alternateDrugAvailable": guideline.get("alternateDrugAvailable"),
            "summary":                (guideline.get("summaryMarkdown") or {}).get("html", ""),
            "relatedGenes": [
                {"symbol": g.get("symbol"), "name": g.get("name")}
                for g in guideline.get("relatedGenes", [])
            ],
            "relatedChemicals": chemicals,
            "citations": [
                drop_empty({
                    "title":   c.get("title"),
                    "authors": c.get("authors"),
                    "journal": c.get("journal"),
                    "year":    c.get("year"),
                    "pubmed":  next(
                        (x["resourceId"] for x in c.get("crossReferences", [])
                         if x.get("resource") == "PubMed"),
                        None,
                    ),
                })
                for c in doc.get("citations", [])
            ],
        })

        for chem in chemicals:
            generic_name = chem.get("name", "").strip()
            pharmgkb_id  = chem.get("id", "").strip()
            if not generic_name:
                continue
            # Skip PharmGKB "Drug Class" entries (e.g. 'antidepressants' PA452229, 'HMG-CoA
            # reductase inhibitors') — these are therapeutic classes, not drugs, and were
            # wrongly materialised as drug_* entries. Real drugs are Type 'Drug'/'Prodrug'/…
            if "drug class" in pgkb_type.get(pharmgkb_id, "").lower():
                n_class_skipped += 1
                continue
            atc_codes = pgkb_atc.get(pharmgkb_id, [])
            reg.add(generic_name, atc_codes, dict(
                atc_codes=atc_codes,
                pharmgkb_ids=[pharmgkb_id] if pharmgkb_id else [],
                _clinpgx=[excerpt],
                _clinpgx_raw=[doc],         # full original JSON for .json output
            ))
            count += 1

    print(f"         {count} ClinPGx chemical-guideline links loaded"
          + (f" ({n_class_skipped} Drug Class entries skipped)." if n_class_skipped else "."))


def load_drugbank(path: Path, reg: DrugRegistry) -> None:
    print(f"  DrugBank: {path.name} (~1.8 GB, iterparse)...", flush=True)
    context = ET.iterparse(str(path), events=("start", "end"))
    _, root = next(context)
    count = 0

    for event, elem in context:
        if event != "end" or elem.tag != TAG_DRUG:
            continue

        drug = _parse_db_drug(elem)
        raw_xml = _drugbank_raw_xml(elem) if drug else None
        root.clear()   # release memory; iterparse reads forward from file
        if not drug:
            continue

        # DrugBank's primary `name` is already the English INN/generic name.
        # `_inn` contains language-variant synonyms (Latin, Spanish, etc.) — keep
        # them only as synonyms for the synonym index, not as the canonical name.
        drug.pop("_inn")
        generic_name = drug["name"]
        synonyms     = drug.pop("_synonyms")
        brands       = drug.pop("_brands")
        atc_codes    = drug.pop("_atc_codes")

        reg.add(generic_name, atc_codes, dict(
            synonyms=synonyms,
            brands=brands,
            atc_codes=atc_codes,
            drugbank_id=drug["drugbank_id"],
            drugbank_name=drug["name"],
            molecule_type=drug.get("molecule_type"),
            external_ids=drug.get("external_ids") or None,
            classification=drug.get("classification") or None,
            categories=drug.get("categories") or [],
            _drugbank=drop_empty(drug),
            _drugbank_xml=raw_xml,
        ))
        count += 1
        if count % 1000 == 0:
            print(f"         {count} DrugBank entries...", flush=True)

    print(f"         {count} DrugBank drugs loaded.")


def _parse_db_drug(elem) -> Optional[dict]:
    db_id = next(
        ((e.text or "").strip() for e in elem.findall(tag("drugbank-id"))
         if e.get("primary") == "true"),
        None,
    )
    if not db_id:
        return None
    name = db_text(elem, "name")
    if not name:
        return None

    synonyms, inns = [], []
    syn_container = elem.find(tag("synonyms"))
    if syn_container is not None:
        for s in syn_container.findall(tag("synonym")):
            t = (s.text or "").strip()
            if t:
                (inns if s.get("coder", "").lower() == "inn" else synonyms).append(t)

    atc_container = elem.find(tag("atc-codes"))
    atc_codes = [
        ac.get("code")
        for ac in (atc_container if atc_container is not None else [])
        if ac.get("code")
    ]

    brands, seen_brands = [], set()
    products = elem.find(tag("products"))
    if products is not None:
        for p in products.findall(tag("product")):
            b = db_text(p, "name")
            if b and b.lower() not in seen_brands:
                seen_brands.add(b.lower())
                brands.append(b)

    groups_container = elem.find(tag("groups"))
    groups = [g.text.strip() for g in (groups_container if groups_container is not None else []) if g.text]

    # WHAT KIND OF DRUG this is, from the three places DrugBank records it:
    #   type=            the molecule class, 'small molecule' | 'biotech' (always present)
    #   <classification> the ClassyFire chemical taxonomy (57% of entries — 62% of small
    #                    molecules, 38% of biotech; note DrugBank spells the kingdom
    #                    'Organic compounds' for small molecules and 'Organic Compounds' for
    #                    biotech, so grouping by it must fold case)
    #   <categories>     MeSH therapeutic/pharmacological classes, e.g. 'Blood Glucose Lowering
    #                    Agents' (~100%) — usually the most useful "drug class" for PK work
    molecule_type = (elem.get("type") or "").strip() or None
    cls_el = elem.find(tag("classification"))
    classification = {}
    if cls_el is not None:
        for xml_tag, key in (("kingdom", "kingdom"), ("superclass", "superclass"),
                             ("class", "class"), ("subclass", "subclass"),
                             ("direct-parent", "direct_parent")):
            val = db_text(cls_el, xml_tag)
            if val:
                classification[key] = val
    cats_el = elem.find(tag("categories"))
    categories, seen_cats = [], set()
    for c in (cats_el.findall(tag("category")) if cats_el is not None else []):
        t = db_text(c, "category")
        if t and t.lower() not in seen_cats:
            seen_cats.add(t.lower())
            categories.append(t)

    return dict(
        drugbank_id=db_id,
        name=name,
        external_ids=_db_external_ids(elem),
        molecule_type=molecule_type,
        classification=classification,
        categories=categories[:30],
        _inn=inns[0] if inns else None,
        _synonyms=inns + synonyms,
        _brands=brands[:50],
        _atc_codes=atc_codes,
        groups=groups,
        cas_number=db_text(elem, "cas-number"),
        # In full, not cut: at 200 characters metformin's clearance ended 'approximately 9'
        # (of 90%), and the Query chat's passages and the reference-values table read these.
        description=db_text(elem, "description"),
        indication=db_text(elem, "indication"),
        mechanism_of_action=db_text(elem, "mechanism-of-action"),
        pharmacodynamics=db_text(elem, "pharmacodynamics"),
        absorption=db_text(elem, "absorption"),
        metabolism=db_text(elem, "metabolism"),
        half_life=db_text(elem, "half-life"),
        volume_of_distribution=db_text(elem, "volume-of-distribution"),
        clearance=db_text(elem, "clearance"),
        protein_binding=db_text(elem, "protein-binding"),
    )


# ── KB writer ─────────────────────────────────────────────────────────────────

def _merge_and_remove(src: Path, dst: Path, dry_run: bool) -> int:
    """Copy files present in *src* but absent in *dst*, then delete *src*.

    Only files that do not already exist in *dst* are copied; existing files in
    *dst* are never overwritten (the canonical copy wins).  Returns the number
    of files copied.
    """
    copied = 0
    for f in sorted(src.rglob("*")):
        if not f.is_file():
            continue
        rel   = f.relative_to(src)
        dst_f = dst / rel
        if not dst_f.exists():
            if not dry_run:
                dst_f.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(str(f), str(dst_f))
            copied += 1
    if not dry_run:
        shutil.rmtree(src)
    return copied


def _cleanup_variant_dirs(root: Path, atc_names: dict, dry_run: bool) -> int:
    """Merge and remove variant drug dirs whose canonical ATC entry also exists.

    Scans every directory in *root* (and KB_DRUGS_NON_ATC) for manifests whose
    generic_name is a word-superset of an ATC canonical name (i.e. the drug is a
    salt/ester form — 'enoxaparin sodium' extends 'enoxaparin') AND the canonical
    directory already exists in *root*.  Merges unique files into the canonical dir
    then removes the variant.  Returns the count of dirs cleaned up.

    Directional rule: only merge when ATC canonical words ⊆ drug name words.
    This prevents merging a single compound into a combination ATC entry (e.g.
    'cilgavimab' would NOT be merged into 'tixagevimab and cilgavimab').
    """
    cleaned = 0
    for search_root in (root, KB_DRUGS_NON_ATC):
        if not search_root.exists():
            continue
        for drug_dir in sorted(search_root.iterdir()):
            if not drug_dir.is_dir() or not drug_dir.name.startswith("drug_"):
                continue
            manifest_path = drug_dir / "manifest.yaml"
            if not manifest_path.exists():
                continue
            try:
                manifest = yaml.safe_load(open(manifest_path, encoding="utf-8")) or {}
            except Exception:
                continue
            generic = manifest.get("generic_name", "")
            if not generic or ";" in generic or " / " in generic:
                continue
            g_words = set(normalize(generic).split()) - _ATC_MATCH_STOPWORDS
            for code in manifest.get("atc_codes", []):
                l5_name = atc_names.get(code, "")
                if not l5_name or normalize(l5_name) == normalize(generic):
                    continue
                if _is_placeholder_atc_name(l5_name):
                    continue          # "combinations" is not an identity to merge into
                a_words = set(normalize(l5_name).split()) - _ATC_MATCH_STOPWORDS
                # Only merge when ATC canonical is a strict word-subset of the drug name.
                # This means drug is more specific (salt/form suffix) and ATC is the
                # canonical INN.  Skip when drug is a subset of ATC (combination) or
                # when ATC is more specific than the drug name.
                if not (a_words and a_words < g_words):
                    continue
                canonical_dir = root / f"drug_{to_slug(l5_name)}"
                if canonical_dir != drug_dir and canonical_dir.exists():
                    n = _merge_and_remove(drug_dir, canonical_dir, dry_run)
                    action = "would merge" if dry_run else "merged"
                    print(f"  [CANONICAL] {drug_dir.name} {action} → {canonical_dir.name} "
                          f"({n} unique file(s))")
                    cleaned += 1
                    break  # dir is gone; stop inner loop

    return cleaned


def _rename_legacy_dirs(drugs_root: Path, non_atc_root: Path, dry_run: bool) -> int:
    """Rename old-style drug dirs (slug without ; / → underscore) to new-style.

    Detects dirs whose directory-name slug was generated without the ';' and '/'
    → underscore substitution.  Merges them into the correctly-named new dir
    (creating it if it doesn't exist yet).  Idempotent.
    """
    renamed = 0
    for search_root in (drugs_root, non_atc_root):
        if not search_root.exists():
            continue
        for drug_dir in sorted(search_root.iterdir()):
            if not drug_dir.is_dir() or not drug_dir.name.startswith("drug_"):
                continue
            mp = drug_dir / "manifest.yaml"
            if not mp.exists():
                continue
            try:
                manifest = yaml.safe_load(open(mp, encoding="utf-8")) or {}
            except Exception:
                continue
            generic = manifest.get("generic_name", "")
            if not generic:
                continue
            old_slug = _legacy_slug(generic)
            new_slug = to_slug(generic)
            if new_slug == old_slug or drug_dir.name != f"drug_{old_slug}":
                continue  # either same slug, or dir already uses new slug
            new_path = search_root / f"drug_{new_slug}"
            if new_path.exists():
                n = _merge_and_remove(drug_dir, new_path, dry_run)
                action = "would merge" if dry_run else "merged"
                print(f"  [RENAME] drug_{old_slug} {action} → drug_{new_slug} ({n} files)")
            else:
                if not dry_run:
                    shutil.move(str(drug_dir), str(new_path))
                action = "would rename" if dry_run else "renamed"
                print(f"  [RENAME] drug_{old_slug} {action} → drug_{new_slug}")
            renamed += 1
    return renamed


def _rebalance_drug_dirs(drugs_root: Path, non_atc_root: Path,
                         atc_names: dict, dry_run: bool,
                         run_date: str | None = None) -> tuple[int, int, dict]:
    """Move drug dirs that are in the wrong root based on their manifest.

    After the registry-based write, stale directories (not in the current registry)
    may still sit in the wrong root.  This scan corrects them:
      - dirs in drugs/ with no valid L5 ATC code → drugs_non_atc/
      - dirs in drugs_non_atc/ that have any valid L5 ATC code → drugs/
        (this includes fixed-dose combinations with dedicated combo ATC codes)

    When moving to drugs/ the manifest atc_codes/atc_combination_codes fields are
    updated to reflect the correct classification.

    Each move is logged (briefly, with WHY — e.g. "no ATC code on file") to the
    moved drug's own changelog.yaml (when run_date is given and not dry_run) and
    returned in *changes* so the caller can fold it into CHANGELOG.md too.

    Returns (moved_to_drugs, moved_to_non_atc, changes).
    """
    moved_to_drugs = moved_to_non_atc = 0
    changes: dict[str, list[str]] = {}

    def _read_manifest(drug_dir: Path):
        mp = drug_dir / "manifest.yaml"
        if not mp.exists():
            return None
        try:
            return yaml.safe_load(open(mp, encoding="utf-8")) or {}
        except Exception:
            return None

    def _move_dir(src: Path, dst_root: Path) -> Path:
        target = dst_root / src.name
        if target.exists():
            _merge_and_remove(src, target, dry_run)
        elif not dry_run:
            shutil.move(str(src), str(target))
        return target

    for drug_dir in sorted(drugs_root.iterdir()):
        if not drug_dir.is_dir() or not drug_dir.name.startswith("drug_"):
            continue
        manifest = _read_manifest(drug_dir)
        if manifest is None:
            continue
        generic  = manifest.get("generic_name", "")
        synonyms = manifest.get("synonyms") or []
        all_codes = sorted(set(
            (manifest.get("atc_codes") or []) +
            (manifest.get("atc_combination_codes") or [])
        ))
        single, combo = _split_atc_codes(all_codes, generic, synonyms, atc_names)
        if not _has_valid_atc(generic, single, combo):
            reason = _atc_reason(single, combo, to_atc=False)
            action = "would move" if dry_run else "moved"
            print(f"  [REBALANCE→non_atc] {drug_dir.name} {action}  ({reason})")
            target = _move_dir(drug_dir, non_atc_root)
            moved_to_non_atc += 1
            if not dry_run:
                note = f"rebalanced: drugs/ -> drugs_non_atc/ ({reason})"
                changes[f"drugs_non_atc/{target.name}"] = [note]
                if run_date:
                    _append_release_note(target, run_date, [note])
        elif not dry_run and (manifest.get("atc_codes") or []) != (single or []):
            # Combination drug still in drugs/ but manifest has stale atc_codes — fix in place.
            mp = drug_dir / "manifest.yaml"
            try:
                m = yaml.safe_load(open(mp, encoding="utf-8")) or {}
            except Exception:
                m = manifest
            m["atc_codes"] = single if single else None
            if combo:
                m["atc_combination_codes"] = combo
            else:
                m.pop("atc_combination_codes", None)
            write_yaml(mp, drop_empty(m))

    if non_atc_root.exists():
        for drug_dir in sorted(non_atc_root.iterdir()):
            if not drug_dir.is_dir() or not drug_dir.name.startswith("drug_"):
                continue
            manifest = _read_manifest(drug_dir)
            if manifest is None:
                continue
            generic  = manifest.get("generic_name", "")
            synonyms = manifest.get("synonyms") or []
            all_codes = sorted(set(
                (manifest.get("atc_codes") or []) +
                (manifest.get("atc_combination_codes") or [])
            ))
            single, combo = _split_atc_codes(all_codes, generic, synonyms, atc_names)
            if _has_valid_atc(generic, single, combo):
                reason = _atc_reason(single, combo, to_atc=True)
                action = "would move" if dry_run else "moved"
                print(f"  [REBALANCE→drugs] {drug_dir.name} {action}  ({reason})")
                target = _move_dir(drug_dir, drugs_root)
                if not dry_run and single:
                    # For single-compound drugs, update the manifest codes.
                    # Combination drugs already have correct atc_combination_codes.
                    target_mp = target / "manifest.yaml"
                    if target_mp.exists():
                        try:
                            m = yaml.safe_load(open(target_mp, encoding="utf-8")) or {}
                        except Exception:
                            m = manifest
                        m["atc_codes"] = single
                        if combo:
                            m["atc_combination_codes"] = combo
                        else:
                            m.pop("atc_combination_codes", None)
                        write_yaml(target_mp, drop_empty(m))
                moved_to_drugs += 1
                if not dry_run:
                    note = f"rebalanced: drugs_non_atc/ -> drugs/ ({reason})"
                    changes[f"drugs/{target.name}"] = [note]
                    if run_date:
                        _append_release_note(target, run_date, [note])

    return moved_to_drugs, moved_to_non_atc, changes


def write_kb(reg: DrugRegistry, root: Path, dry_run: bool, atc_names: dict,
             drugbank_loaded: bool = True) -> dict:
    # Snapshot BEFORE mkdir/the loop populate anything: true "is the knowledgebase
    # empty" check. CHANGELOG.md's own existence is NOT a valid proxy for this — the
    # knowledgebase can predate this changelog feature, in which case treating it as
    # a fresh build would wrongly suppress real per-drug diffs (moves, renames, new
    # source records) against the drugs that already existed.
    first_run = not (any(root.glob("drug_*")) or any(KB_DRUGS_NON_ATC.glob("drug_*")))

    root.mkdir(parents=True, exist_ok=True)
    KB_DRUGS_NON_ATC.mkdir(parents=True, exist_ok=True)
    total = len(reg)
    print(f"\nWriting {total} drug directories: ATC -> {root}, "
          f"non-ATC -> {KB_DRUGS_NON_ATC}...", flush=True)
    written = moved = merged = 0
    run_date = datetime.now(timezone.utc).isoformat(timespec="seconds")
    drug_changes: dict[str, list[str]] = {}

    for drug_slug, entry in reg.items():
        notes: list[str] = []
        single_atc, combo_atc = _split_atc_codes(
            entry.get("atc_codes", []),
            entry["generic_name"],
            entry.get("synonyms", []),
            atc_names,
        )
        in_atc = _has_valid_atc(entry["generic_name"], single_atc, combo_atc)
        dest_root = root if in_atc else KB_DRUGS_NON_ATC
        alt_root  = KB_DRUGS_NON_ATC if in_atc else root
        drug_name = f"drug_{drug_slug}"
        drug_path = dest_root / drug_name
        alt_path  = alt_root  / drug_name

        # Move the directory if it currently lives in the wrong root
        if alt_path.exists() and not drug_path.exists():
            reason = _atc_reason(single_atc, combo_atc, to_atc=in_atc)
            label = f"{alt_root.name}/{drug_name} → {dest_root.name}/"
            if dry_run:
                print(f"  [MOVE] {label}  ({reason})")
            else:
                shutil.move(str(alt_path), str(drug_path))
                print(f"  [MOVE] {label}  ({reason})")
                notes.append(f"moved: {alt_root.name}/ -> {dest_root.name}/ ({reason})")
            moved += 1
        elif alt_path.exists() and drug_path.exists():
            # Duplicate exists in both roots: merge unique files into dest, then remove alt.
            n = _merge_and_remove(alt_path, drug_path, dry_run)
            action = "would merge+remove" if dry_run else "merged+removed"
            print(f"  [MERGE] {alt_root.name}/{drug_name} {action} "
                  f"({n} unique file(s) copied to {dest_root.name}/)  "
                  f"(duplicate entry in both roots)")
            merged += 1
            if not dry_run:
                notes.append(f"merged duplicate from {alt_root.name}/ ({n} file(s)) "
                            f"(duplicate entry in both roots)")

        # Merge any legacy-named directory (old slug without ; / → underscore) into the new one.
        legacy = _legacy_slug(entry["generic_name"])
        if legacy != drug_slug:
            legacy_name = f"drug_{legacy}"
            for search_root in (dest_root, alt_root):
                legacy_path = search_root / legacy_name
                if legacy_path.exists() and legacy_path != drug_path:
                    n = _merge_and_remove(legacy_path, drug_path, dry_run)
                    action = "would merge" if dry_run else "merged"
                    print(f"  [RENAME] {legacy_name} {action} → {drug_name} "
                          f"({n} unique file(s))  (legacy slug format)")
                    merged += 1
                    if not dry_run:
                        notes.append(f"merged legacy dir {legacy_name} ({n} file(s)) "
                                    f"(legacy slug format)")
                    break

        if not dry_run:
            drug_path.mkdir(exist_ok=True)
            (drug_path / "papers").mkdir(exist_ok=True)
            src = drug_path / "sources"
            src.mkdir(exist_ok=True)

            notes.extend(_write_manifest(drug_path, entry, atc_names,
                                         drugbank_loaded=drugbank_loaded))

            if entry["_drugbank"]:
                write_yaml(src / "drugbank.yaml", entry["_drugbank"])
            if entry["_drugbank_xml"]:
                (src / "drugbank.xml").write_text(entry["_drugbank_xml"], encoding="utf-8")

            if entry["_ema_medicines"]:
                new_ema = [drop_empty(r) for r in entry["_ema_medicines"]]
                added, _ = _diff_ids(_read_yaml_list(src / "ema_medicines.yaml"), new_ema,
                                     lambda r: r.get("ema_product_number"))
                if added:
                    notes.append(f"EMA: new record(s) {', '.join(sorted(added))}")
                write_yaml(src / "ema_medicines.yaml", new_ema)
                write_json(src / "ema_medicines.json", entry["_ema_medicines"])
            if entry["_ema_orphan"]:
                write_yaml(src / "ema_orphan.yaml", [drop_empty(r) for r in entry["_ema_orphan"]])
                write_json(src / "ema_orphan.json", entry["_ema_orphan"])

            if entry["_atc"]:
                write_yaml(src / "atc.yaml", [drop_empty(r) for r in entry["_atc"]])
                write_csv(src / "atc.csv", entry["_atc"], ATC_FIELDNAMES)

            if entry["_clinpgx"]:
                added, _ = _diff_ids(_read_yaml_list(src / "clinpgx_guidelines.yaml"),
                                     entry["_clinpgx"], lambda r: r.get("id"))
                if added:
                    notes.append(f"clinpgx: new guideline(s) {', '.join(sorted(added))}")
                write_yaml(src / "clinpgx_guidelines.yaml", entry["_clinpgx"])
            if entry["_clinpgx_raw"]:
                write_json(src / "clinpgx_guidelines.json", entry["_clinpgx_raw"])

            _append_release_note(drug_path, run_date, notes)
            if notes:
                drug_changes[f"{dest_root.name}/{drug_name}"] = notes

        written += 1
        if written % 2000 == 0:
            print(f"  {written}/{total} written...", flush=True)

    label = "(dry-run)" if dry_run else "written"
    print(f"  Done: {written} drug directories {label}.", end="")
    if moved:
        print(f" Moved {moved} director{'y' if moved == 1 else 'ies'} between roots.", end="")
    if merged:
        print(f" Resolved {merged} duplicate{'s' if merged != 1 else ''} (merge+remove).", end="")
    print()

    # Merge any residual variant directories (e.g. from previous builds) into their
    # canonical ATC entries.  This is idempotent — on a clean build nothing remains.
    cleaned = _cleanup_variant_dirs(root, atc_names, dry_run)
    if cleaned:
        print(f"  Merged {cleaned} variant director{'y' if cleaned == 1 else 'ies'} "
              "into canonical ATC entries.")

    # Rename old-style dirs (before ; / → _ fix) to current slug format.
    renamed = _rename_legacy_dirs(root, KB_DRUGS_NON_ATC, dry_run)
    if renamed:
        print(f"  Renamed {renamed} legacy director{'y' if renamed == 1 else 'ies'} "
              "to current slug format.")

    # Rebalance: move any dirs that are in the wrong root based on their manifest.
    # This catches stale directories from previous builds that are no longer in the
    # current registry (so the registry-based move logic above never saw them).
    to_drugs, to_non_atc, rebalance_changes = _rebalance_drug_dirs(
        root, KB_DRUGS_NON_ATC, atc_names, dry_run, run_date=run_date)
    if to_drugs or to_non_atc:
        print(f"  Rebalanced: {to_non_atc} dir(s) → drugs_non_atc/, "
              f"{to_drugs} dir(s) → drugs/.")
    drug_changes.update(rebalance_changes)

    # Change summary: console (always) + CHANGELOG.md (always; per-drug detail only
    # when this isn't the very first build — see _write_changelog's docstring).
    if not dry_run:
        if drug_changes:
            counts: dict[str, int] = {}
            for ns in drug_changes.values():
                for n in ns:
                    cat = _note_category(n)
                    counts[cat] = counts.get(cat, 0) + 1
            breakdown = ", ".join(f"{v} {k}" for k, v in sorted(counts.items()))
            print(f"\nChanges this run: {len(drug_changes)} drug(s) changed ({breakdown}).")
        elif not first_run:
            print("\nChanges this run: none.")
        _write_changelog(run_date, written, moved, merged, drug_changes, first_run)
        print(f"CHANGELOG.md updated: {CHANGELOG_PATH}")

    return drug_changes


def _write_manifest(drug_path: Path, entry: dict, atc_names: dict,
                    drugbank_loaded: bool = True) -> list[str]:
    """Merge entry into drug_path/manifest.yaml; return a list of brief change
    descriptions (rename, new ATC code(s), DrugBank id change) for release_notes.yaml."""
    manifest_path = drug_path / "manifest.yaml"
    existing: dict = {}
    if manifest_path.exists():
        try:
            with open(manifest_path, encoding="utf-8") as f:
                existing = yaml.safe_load(f) or {}
        except Exception:
            pass

    notes: list[str] = []
    if (existing.get("generic_name") and entry.get("generic_name")
            and normalize(existing["generic_name"]) != normalize(entry["generic_name"])):
        notes.append(f"renamed: {existing['generic_name']!r} -> {entry['generic_name']!r}")


    def reconcile_list(key: str) -> list:
        """Authoritative merge for source-derived name lists (synonyms/brands).

        synonyms/brands come almost entirely from DrugBank. When DrugBank was loaded
        this run the registry list is authoritative and REPLACES the existing one —
        including replacing with an EMPTY list — so stale/wrongly-merged names a
        previous (buggy) run left behind are shed (e.g. co-ingredient synonyms a shared
        combination ATC code dragged in, which now correctly resolve to a different
        drug and so no longer appear here). When DrugBank was NOT loaded (the ~1.8 GB
        XML is optional and regenerated locally), fall back to union with existing so a
        skipped source never wipes previously-collected data.
        """
        new = entry.get(key) or []
        if drugbank_loaded:
            src = new
        else:
            if not new:
                return list(existing.get(key, []))
            src = list(existing.get(key, [])) + list(new)
        out, seen = [], set()
        for item in src:
            k = normalize(item)
            if k not in seen:
                out.append(item)
                seen.add(k)
        return out

    def merge_id_list(key: str) -> list:
        return sorted(set(existing.get(key, []) + entry.get(key, [])))

    generic  = existing.get("generic_name") or entry["generic_name"]
    synonyms = reconcile_list("synonyms")
    brands   = reconcile_list("brands")

    # Collect all codes from both fields of the existing manifest plus new sources,
    # then re-classify so combination codes never bleed into atc_codes.
    all_codes = sorted(set(
        existing.get("atc_codes", []) +
        existing.get("atc_combination_codes", []) +
        entry.get("atc_codes", [])
    ))
    single_atc, combo_atc = _split_atc_codes(all_codes, generic, synonyms, atc_names)

    new_atc = set(single_atc) - set(existing.get("atc_codes", []))
    if new_atc:
        notes.append(f"new ATC code(s): {', '.join(sorted(new_atc))}")

    manifest: dict = {
        "generic_name": generic,
        "synonyms":     synonyms,
        "brands":       brands,
        "atc_codes":    single_atc,
    }
    if combo_atc:
        manifest["atc_combination_codes"] = combo_atc

    old_drugbank_id = existing.get("drugbank_id")
    new_drugbank_id = entry.get("drugbank_id")
    if new_drugbank_id and old_drugbank_id and old_drugbank_id != new_drugbank_id:
        notes.append(f"DrugBank id changed: {old_drugbank_id} -> {new_drugbank_id}")
    elif new_drugbank_id and not old_drugbank_id:
        notes.append(f"DrugBank id added: {new_drugbank_id}")

    # Drug CLASS. Prefer this run's DrugBank values, fall back to what the manifest already
    # holds, so a build without the (optional, ~1.8 GB) DrugBank XML never wipes them.
    for cls_field in ("molecule_type", "classification"):
        val = entry.get(cls_field) or existing.get(cls_field)
        if val:
            manifest[cls_field] = val
    cats = entry.get("categories") or existing.get("categories") or []
    if cats:
        manifest["categories"] = cats
    # Cross-database identifiers, flat and toxin-compatible (see _db_external_ids).
    for field, val in (entry.get("external_ids") or {}).items():
        manifest[field] = val
    for field in list(_DB_EXT_ID_MAP.values()) + list(_DB_CALC_PROPS.values()) + ["unii"]:
        if field not in manifest and existing.get(field):
            manifest[field] = existing[field]

    for id_field in ("drugbank_id", "drugbank_name"):
        val = existing.get(id_field) or entry.get(id_field)
        if val:
            manifest[id_field] = val

    # A WHO catch-all row is not a substance. The flag is what makes literature retrieval
    # skip it and keeps the ATC view from reporting its deliberate name as drift.
    if entry.get("atc_placeholder") or existing.get("atc_placeholder"):
        kind = entry.get("atc_placeholder_kind") or existing.get("atc_placeholder_kind") or ""
        code = (manifest.get("atc_codes") or [""])[0]
        manifest["atc_placeholder"] = True
        manifest["atc_placeholder_kind"] = kind
        manifest["atc_placeholder_note"] = (
            f"WHO ATC catch-all row: {code} is named {kind!r} in the ATC index, which names "
            f"no substance. This entity is named for its level-4 parent and is NOT a drug — "
            f"literature retrieval skips it.")
    for list_field in ("ema_product_numbers", "eu_designation_numbers", "pharmgkb_ids"):
        merged = merge_id_list(list_field)
        if merged:
            manifest[list_field] = merged

    write_yaml(manifest_path, drop_empty(manifest))
    return notes


# ── Main ──────────────────────────────────────────────────────────────────────

def build_kb(dry_run: bool = False, clean: bool = False) -> None:
    """Build the drug knowledgebase from all sources.

    Args:
        dry_run: Parse sources and report counts without writing files.
        clean:   Remove knowledgebase/drugs/ before writing (avoids stale dirs from merges).
    """
    print("Building drug knowledgebase...\n")
    atc_names = _load_atc_names(ATC_CSV_DIR) if ATC_CSV_DIR.exists() else {}
    reg = DrugRegistry(atc_names)

    sources = [
        (ATC_CSV_DIR.exists(),         lambda: load_atc(ATC_CSV_DIR, reg),                                ATC_CSV_DIR),
        (EMA_MEDICINES_JSON.exists(),  lambda: load_ema_medicines(EMA_MEDICINES_JSON, reg),               EMA_MEDICINES_JSON),
        (EMA_ORPHAN_JSON.exists(),     lambda: load_ema_orphan(EMA_ORPHAN_JSON, reg),                     EMA_ORPHAN_JSON),
        (CLINPGX_GUIDELINES.exists(),  lambda: load_clinpgx(CLINPGX_GUIDELINES, CLINPGX_DRUGS_TSV, reg), CLINPGX_GUIDELINES),
        (DRUGBANK_XML.exists(),        lambda: load_drugbank(DRUGBANK_XML, reg),                          DRUGBANK_XML),
    ]
    for exists, loader, path in sources:
        if exists:
            loader()
        else:
            print(f"  [SKIP] Not found: {path}")
        print()

    merges = reg.consolidate()
    print(f"Post-load synonym consolidation: {merges} entries merged.")
    atc_merges = reg.consolidate_atc_canonical(atc_names)
    if atc_merges:
        print(f"ATC canonical consolidation: {atc_merges} salt/variant entries merged into INN entries.")
    print(f"Total unique drugs: {len(reg)}\n")

    if clean and not dry_run:
        for root in (KB_DRUGS, KB_DRUGS_NON_ATC):
            if root.exists():
                print(f"Removing {root} (--clean)...")
                shutil.rmtree(root)

    write_kb(reg, KB_DRUGS, dry_run=dry_run, atc_names=atc_names,
             drugbank_loaded=DRUGBANK_XML.exists())

    if not dry_run:
        print(f"\nKnowledgebase written to: {KB_DRUGS}")


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description="Build drug knowledgebase from all sources.")
    parser.add_argument("--dry-run", action="store_true",
                        help="Parse sources and report counts without writing files.")
    parser.add_argument("--clean", action="store_true",
                        help="Remove knowledgebase/drugs/ before writing (avoids stale dirs from merges).")
    args = parser.parse_args(argv)
    build_kb(dry_run=args.dry_run, clean=args.clean)


if __name__ == "__main__":
    main()
