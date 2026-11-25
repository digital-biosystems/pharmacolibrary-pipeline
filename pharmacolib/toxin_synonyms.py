"""
toxin_synonyms.py — give a toxin the name its literature uses.

A T3DB record carries IUPAC and registry synonyms and no acronym, while toxicology papers use
the acronym almost exclusively. The identity checks all read the manifest's synonym list, so
the mismatch is silent and expensive in both directions:

  * `_screen_on_target` (scholarv2) drops the paper. The popPK screen answers
    `dose_compound: TCDD`, no manifest name matches, and a genuine toxicokinetic paper is
    recorded as "models other drug(s)". 1267-TCDD lost Emond_2005, Michalek_1999 and
    Michalek_2002 that way; 2378-TCDD lost Aylward_2005, Emond_2006 and Kossack_2023.
  * `paper_names_substance` (review_params) refuses it, since the title and abstract say
    "TCDD" and the manifest never does.
  * the PubMed and Europe PMC queries never ask for the acronym at all.

Two sources, both offline and deterministic — no model call:

  1. CONGENER SHORTHAND, derived. Chlorinated and brominated dibenzo-p-dioxins and
     dibenzofurans have a standard WHO/EPA abbreviation built from the halogen-count prefix
     and the ring system: 2,3,7,8-tetrachlorodibenzo-p-dioxin → TCDD and 2,3,7,8-TCDD,
     1,2,3,7,8-pentachlorodibenzofuran → PeCDF and 1,2,3,7,8-PeCDF. The store holds hundreds
     of these congeners, so deriving beats enumerating.

  2. A CURATED TABLE, data/inputs/toxin_extra_synonyms.yaml, for everything else (PFOA, TCE,
     DEHP, radiocesium …). Its header records which acronyms are deliberately left out as too
     ambiguous to match on.

  python -m pharmacolib.toxin_synonyms --dry-run     # what would change
  python -m pharmacolib.toxin_synonyms --apply       # patch existing manifests
"""
from __future__ import annotations

import argparse
import re

import yaml

from pharmacolib import paths

TABLE = paths.INPUTS / "toxin_extra_synonyms.yaml"

# Halogen-count prefix → the letter(s) the WHO/EPA shorthand uses. 'deca' and 'nona' have no
# conventional dioxin/furan abbreviation (they do not exist for these ring systems) and are
# absent on purpose.
_MULTIPLIER = {
    "mono": "M", "di": "D", "tri": "Tr", "tetra": "T",
    "penta": "Pe", "hexa": "Hx", "hepta": "Hp", "octa": "O",
}
# ring system → the shorthand's tail, per halogen
_RING = {
    "dibenzo-p-dioxin": {"chloro": "CDD", "bromo": "BDD"},
    "dibenzofuran": {"chloro": "CDF", "bromo": "BDF"},
}
_CONGENER_RE = re.compile(
    r"^(?P<pos>\d(?:\s*,\s*\d)*)\s*-\s*"
    r"(?P<mult>mono|di|tri|tetra|penta|hexa|hepta|octa|nona|deca)"
    r"(?P<halogen>chloro|bromo)"
    r"(?P<ring>dibenzo-?p?-?dioxin|dibenzofuran)$",
    re.IGNORECASE)


def _norm_ring(ring: str) -> str:
    r = ring.lower().replace("_", "-")
    return "dibenzofuran" if "furan" in r else "dibenzo-p-dioxin"


def congener_acronyms(common_name: str) -> list[str]:
    """['TCDD', '2,3,7,8-TCDD'] for '2,3,7,8-Tetrachlorodibenzo-p-dioxin', else [].

    Only a name whose substitution positions are all single digits is abbreviated. The store
    holds a few names that number a position 10 or higher
    (1,2,3,4,6,7,8,9,10,10,11,11-dodecachloro-…-dimethanodibenzofuran); those are not congeners
    of this ring system and have no shorthand, so they are left alone rather than guessed at.
    """
    m = _CONGENER_RE.match((common_name or "").strip())
    if not m:
        return []
    letter = _MULTIPLIER.get(m.group("mult").lower())
    if not letter:
        return []
    tail = _RING[_norm_ring(m.group("ring"))].get(m.group("halogen").lower())
    if not tail:
        return []
    short = f"{letter}{tail}"
    digits = re.findall(r"\d", m.group("pos"))
    # ONLY the 2,3,7,8-substituted congener is named, and only by the bare acronym.
    #
    # In the literature an unqualified "TCDD" always means 2,3,7,8-TCDD, and that is where
    # essentially all the toxicokinetic work is. There are 22 tetrachloro positional isomers, so
    # giving the bare name to all of them would let 1,2,6,7-TCDD claim the whole 2,3,7,8
    # literature — the cross-substance contamination this change exists to stop, in a new form.
    #
    # The position-qualified form ("1,2,6,7-TCDD") was tried for the other isomers and removed.
    # _screen_on_target substring-matches in BOTH directions for a name of 5+ characters, so a
    # manifest holding "1,2,6,7-TCDD" matches a paper whose dose_compound is the bare "TCDD"
    # ("tcdd" in "1,2,6,7-tcdd") — the qualification defeated itself and 1267-TCDD accepted
    # Michalek_1999 again. A minor isomer keeps its systematic name only; losing the rare paper
    # that writes it as "1,2,6,7-TCDD" is far cheaper than re-admitting the 2,3,7,8 corpus to
    # all 22 of them.
    return [short] if digits == ["2", "3", "7", "8"] else []


def load_table() -> dict:
    """{slug: [extra names]} from the curated file, or {} when it is absent.

    A MALFORMED table is reported, not swallowed. The first version of the file was invalid
    YAML (an unquoted 'benzo[a]pyrene' inside a flow sequence); this function returned {}, every
    curated name was silently inert, and the only symptom was a test asserting PFOA that failed
    for no visible reason. An empty table and a broken table must not look the same.
    """
    if not TABLE.is_file():
        print(f"[toxin_synonyms] WARNING: no curated table at {TABLE} — "
              "only derived congener acronyms will be added")
        return {}
    try:
        data = yaml.safe_load(TABLE.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError) as e:
        print(f"[toxin_synonyms] ERROR: {TABLE} is unreadable, so NO curated name will be "
              f"added: {type(e).__name__}: {e}")
        return {}
    if not isinstance(data, dict):
        print(f"[toxin_synonyms] ERROR: {TABLE} must be a mapping of slug → [names], "
              f"got {type(data).__name__} — no curated name will be added")
        return {}
    out = {}
    for slug, names in data.items():
        if isinstance(names, str):
            names = [names]
        out[str(slug)] = [str(n) for n in (names or []) if str(n).strip()]
    return out


def extra_synonyms(manifest: dict, slug: str = "", table: dict | None = None) -> list[str]:
    """Every name to ADD to this toxin's synonyms — curated plus derived, minus what it has."""
    table = load_table() if table is None else table
    common = str((manifest or {}).get("common_name") or "")
    # Curated and derived ONLY. Harvesting parenthesised fragments out of the T3DB names was
    # tried and removed: chemical nomenclature puts oxidation states, stereodescriptors and
    # formula pieces in parentheses, so it proposed 'II' for zinc, 'VI' for zinc chromate,
    # 'ClO3', '9CI', '1H', 'T-4' and '2R,5S' — 1,181 of 3,575 toxins "gained a name", almost all
    # junk, and a two-character token matches nearly any paper. T3DB does not in fact write the
    # acronym in the name, so the heuristic earned nothing and risked everything.
    found: list[str] = list(table.get(slug) or [])
    found += congener_acronyms(common)
    have = {str(n).strip().lower() for n in ((manifest or {}).get("synonyms") or [])}
    have.add(common.strip().lower())
    out: list[str] = []
    for n in found:
        key = n.strip().lower()
        if key and key not in have:
            have.add(key)
            out.append(n.strip())
    return out


def enrich(manifest: dict, slug: str = "", table: dict | None = None) -> list[str]:
    """Append the missing names to *manifest* in place. Returns what was added."""
    add = extra_synonyms(manifest, slug, table)
    if add:
        manifest["synonyms"] = list(manifest.get("synonyms") or []) + add
    return add


def apply_to_store(dry_run: bool = True, verbose: bool = True) -> dict:
    """Patch every existing toxin manifest. Idempotent: a second run adds nothing.

    Kept separate from build_toxins so the fix does not require re-parsing the T3DB XML and
    rewriting every sources/ file for 3,575 toxins.
    """
    table = load_table()
    # A curated key naming a slug that does not exist is silent waste — the store spells
    # Benzo[a]pyrene 'benzoapyrene' and DEHP 'di2_ethylhexylphthalate', not what a reader would
    # guess. Report them rather than let the table rot against a renamed store.
    dead = sorted(s for s in table if not (paths.TOXINS / f"toxin_{s}").is_dir())
    if dead and verbose:
        print(f"[toxin_synonyms] WARNING: {len(dead)} curated key(s) match no toxin directory "
              f"and do nothing: {', '.join(dead)}")
    changed, total = {}, 0
    for d in paths.iter_toxin_dirs():
        mp = d / "manifest.yaml"
        if not mp.is_file():
            continue
        total += 1
        try:
            m = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            continue
        if not isinstance(m, dict):
            continue
        slug = d.name[len("toxin_"):]
        add = enrich(m, slug, table)
        if not add:
            continue
        changed[slug] = add
        if verbose:
            print(f"[toxin_synonyms] {slug}: + {', '.join(add)}")
        if not dry_run:
            mp.write_text(yaml.safe_dump(m, allow_unicode=True, sort_keys=False,
                                         default_flow_style=False), encoding="utf-8")
    if verbose:
        verb = "would gain" if dry_run else "gained"
        print(f"[toxin_synonyms] {len(changed)}/{total} toxin(s) {verb} a name")
    return changed


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--dry-run", action="store_true", help="report what would change")
    g.add_argument("--apply", action="store_true", help="write the manifests")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()
    apply_to_store(dry_run=args.dry_run, verbose=not args.quiet)


if __name__ == "__main__":
    main()
