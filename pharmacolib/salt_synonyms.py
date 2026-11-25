#!/usr/bin/env python3
"""
salt_synonyms.py — give salt-form drugs the synonyms their literature actually uses.

A salt is dosed as the salt and MEASURED as the parent moiety: a PK study of sodium
salicylate reports salicylic acid, never "sodium salicylate". scholarv2's on-target filter
(_screen_on_target) scopes a screened paper to the drug by matching the paper's
dose_compound / primary_analyte against the drug's name set, which is built from the
manifest's generic_name + synonyms + brands. A salt whose manifest has `synonyms: []`
therefore rejects its own literature as "a different drug":

    sodium_salicylate  Lowenthal_1974  is_poppk=yes
        dose_compound   : 'salicylic acid'
        primary_analyte : 'salicylic acid'
        accepted names  : ['sodium salicylate', 'sodium_salicylate', ...]
        -> dropped 1 off-target paper(s) (different drug)

That was the ONLY on-target popPK paper among 47 for that drug, so the whole extraction
produced nothing — no locate/transcribe/interpret caches were ever written.

This writes the parent moiety into the manifest's `synonyms` as DATA, rather than loosening
the filter for every drug. The filter keeps its teeth (it exists to catch an amikacin review
screened for amoxicillin); only the drugs that need the extra name get it.

Derivation, not a lookup: these drugs have no DrugBank record to read synonyms from —
drug_sodium_salicylate/sources/ holds only atc.yaml/atc.csv/cpic.yaml.

    python -m pharmacolib.salt_synonyms              # dry run, report only
    python -m pharmacolib.salt_synonyms --apply
    python -m pharmacolib.salt_synonyms --drug sodium_salicylate --apply
"""
from __future__ import annotations

import argparse
import re

import yaml

from pharmacolib import paths

# Counter-ions and salt/hydrate qualifiers that are NOT part of the measured moiety.
# Leading forms ("sodium salicylate") and trailing forms ("amitriptyline hydrochloride")
# both occur; each is stripped from its own end only.
_LEADING = {
    "sodium", "potassium", "calcium", "magnesium", "lithium", "zinc", "aluminium",
    "aluminum", "ammonium", "choline", "meglumine", "ferrous", "ferric", "silver",
}
_TRAILING = {
    "hydrochloride", "hydrobromide", "hydroiodide", "sulfate", "sulphate", "phosphate",
    "nitrate", "acetate", "tartrate", "bitartrate", "citrate", "maleate", "fumarate",
    "succinate", "malate", "mesylate", "mesilate", "besylate", "besilate", "tosylate",
    "oxalate", "lactate", "gluconate", "stearate", "palmitate", "valerate", "propionate",
    "dipropionate", "furoate", "xinafoate", "pamoate", "embonate", "edetate", "napadisylate",
    "sodium", "potassium", "calcium", "magnesium", "monohydrate", "dihydrate", "anhydrous",
    "hemihydrate", "trihydrate",
}


# Words that are an ANION or a mineral form, never a parent drug. A first pass stripped the
# leading token blindly and produced 'zinc oxide' -> 'oxide', 'zinc iodide' -> 'iodide',
# 'zinc sulfate' -> 'sulfate'. Those are wrong twice over: for a mineral the metal IS the
# active moiety, and adding 'sulfate' to a name set would make every sulfate paper on-target,
# which is precisely the false accept _screen_on_target exists to prevent.
_NOT_A_PARENT = {
    "oxide", "peroxide", "hydroxide", "dihydroxide", "trihydroxide", "iodide", "bromide",
    "chloride", "fluoride", "sulfate", "sulphate", "sulfide", "carbonate", "bicarbonate",
    "phosphate", "nitrate", "nitrite", "citrate", "acetate", "lactate", "gluconate",
    "glycinate", "picolinate", "aspartate", "tartrate", "malate", "maleate", "fumarate",
    "succinate", "oxalate", "stearate", "palmitate", "borate", "silicate", "molybdate",
    "selenate", "selenite", "chromate", "orotate", "ascorbate", "salt", "hydrate",
    "propionate", "valerate", "benzoate", "monofluorophosphate", "tetradecyl",
}

# Metals/elements that are themselves the active substance in a mineral product — never a
# counter-ion to strip.
_ACTIVE_ELEMENTS = {"zinc", "silver", "ferrous", "ferric", "lithium", "aluminium", "aluminum"}


def parent_moiety(name: str) -> list[str]:
    """Extra names a salt's literature is likely to use, or [].

    Two derivations, both conservative:
      'sodium salicylate'          -> 'salicylate'  and  'salicylic acid'
      'amitriptyline hydrochloride'-> 'amitriptyline'

    The '-ate' -> '-ic acid' step matters because the on-target check is a substring match:
    'salicylate' and 'salicylic acid' share no substring, so stripping the counter-ion alone
    would not have rescued the sodium salicylate case.
    """
    n = re.sub(r"\s+", " ", str(name or "").strip().lower())
    if not n or " " not in n:
        return []
    words = n.split(" ")
    out: list[str] = []

    core = list(words)
    while len(core) > 1 and core[0] in _LEADING and core[0] not in _ACTIVE_ELEMENTS:
        core = core[1:]
    while len(core) > 1 and core[-1] in _TRAILING:
        core = core[:-1]
    if core == words:
        return []                          # nothing stripped: not a salt form we recognise

    parent = " ".join(core).strip()
    if len(parent) < 6:
        return []                          # too short to match on safely
    if parent in _NOT_A_PARENT or parent.rstrip(",") in _NOT_A_PARENT:
        return []                          # an anion, not the drug
    if parent in _ACTIVE_ELEMENTS:
        return []                          # 'ferrous fumarate' -> 'ferrous': a metal, not a drug
    # 'sodium fluoride, combinations' -> 'fluoride, combinations' and 'sodium iodide (131I)'
    # -> 'iodide (131i)': the head word is still an anion, and because the on-target check is
    # a BIDIRECTIONAL substring match, keeping it would let any fluoride/iodide paper match.
    if parent.split()[0].strip(",()") in _NOT_A_PARENT:
        return []
    if any(w in _NOT_A_PARENT for w in parent.split()) and len(parent.split()) == 1:
        return []
    out.append(parent)

    # the acid the '-ate' anion comes from: salicylate -> salicylic acid
    if parent.endswith("ate") and len(parent) > 6:
        out.append(parent[:-3] + "ic acid")
    return [o for o in out if o and o != n]


def _load(p):
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def apply(drug: str | None = None, *, do_write: bool = False,
          papers_only: bool = True) -> dict:
    """Add derived parent-moiety names to each salt drug's manifest synonyms. Idempotent."""
    dirs = ([paths.find_drug_dir_fuzzy(drug) or paths.find_drug_dir(drug)] if drug
            else sorted(paths.iter_drug_dirs()))
    stats = {"scanned": 0, "salts": 0, "updated": 0, "already": 0}
    for d in dirs:
        if not d or not d.is_dir():
            continue
        stats["scanned"] += 1
        if papers_only and not any((d / "papers").glob("*_metadata.yaml")):
            continue                       # no literature: a synonym changes nothing here
        mp = d / "manifest.yaml"
        m = _load(mp)
        gen = m.get("generic_name")
        extra = parent_moiety(gen)
        if not extra:
            continue
        stats["salts"] += 1
        have = {str(s).strip().lower() for s in (m.get("synonyms") or [])}
        new = [e for e in extra if e not in have]
        if not new:
            stats["already"] += 1
            continue
        stats["updated"] += 1
        print(f"  {d.name[5:]:44s} {gen!r} += {new}")
        if do_write:
            m["synonyms"] = list(m.get("synonyms") or []) + new
            mp.write_text(yaml.safe_dump(m, allow_unicode=True, sort_keys=False,
                                         default_flow_style=False), encoding="utf-8")
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug", help="one drug (default: every drug in the KB)")
    ap.add_argument("--apply", action="store_true", help="write the manifests (default: dry run)")
    ap.add_argument("--all-drugs", action="store_true",
                    help="include drugs with no retrieved literature (default: skip them — a "
                         "synonym cannot help a drug with no papers)")
    args = ap.parse_args()
    st = apply(args.drug, do_write=args.apply, papers_only=not args.all_drugs)
    print(f"\nscanned={st['scanned']}  salt-form={st['salts']}  "
          f"{'updated' if args.apply else 'would update'}={st['updated']}  "
          f"already-had={st['already']}")
    if not args.apply and st["updated"]:
        print("dry run — re-run with --apply to write")


if __name__ == "__main__":
    main()
