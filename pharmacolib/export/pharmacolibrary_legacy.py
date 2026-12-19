#!/usr/bin/env python3
"""
export/pharmacolibrary_legacy.py — remove the 06/2025 machine-generated drug models from the
Pharmacolibrary Modelica library.

Those models (one per ATC code, parameters written by GPT-4.1 with no reviewed source) were
the library's content until export.pharmacolibrary_models started writing models extracted
from papers. A drug that has such a model keeps it as its default {Drug}; this step removes
what is left of the old generation, and every package it empties.

LEGACY. A model file under Drugs/ (not Substances) is legacy when its revisions name the
06/2025 generation — "LLM(GPT4.1)" or "06/2025 initial generated model" (342 models, the
truncated-name and combination entries, carry only the second) — and it does not carry the
mark of export.pharmacolibrary_models.

KEPT, each with its reason in the report:
  keep-list      the class is named in Pharmacolibrary/Resources/Models/legacy_keep.txt
                 (one class per line, the full path or its last two parts
                 'N05CD08_Midazolam.Midazolam'; '#' starts a comment). The file belongs to the
                 library and is the place for a person's decision.
  hand-tuned     someone changed the generated values in 25.09 (its extends of the ATC model
                 carried a modification list) — the exporter's own rule for a default it must
                 not overwrite (pharmacolibrary_models._hand_tuned).
  revised        its revision history has an entry a person wrote after the generation.
  own variant    its name is not the package default nor {default}_{n} — a variant a person
                 named ({Drug}_IM, {Drug}_1C), by the library's naming convention.
  referenced     a class that stays (an Example, a hand-written model, another kept model)
                 names it. Removing it would break that class; repoint the reference or add
                 the model to the keep-list, then run again.

Nothing is removed without --apply. The report lists every kept legacy model and, with
--list, every model to remove.

    python -m pharmacolib.export.pharmacolibrary_legacy --lib ~/Projects/Pharmacolibrary            # dry run
    python -m pharmacolib.export.pharmacolibrary_legacy --lib ~/Projects/Pharmacolibrary --apply
"""
from __future__ import annotations

import argparse
import re
import subprocess
from collections import Counter
from pathlib import Path

from pharmacolib.export import pharmacolibrary_models as pm

GENERATED_2025 = "06/2025 initial generated model"
KEEP_REL = Path("Resources") / "Models" / "legacy_keep.txt"
_SKIP_DIRS = {"Substances"}
_HAND_TUNED = r"extends\s+(?:Pharmacolibrary\.)?(?:Drugs\.)?ATC\.[A-Z]\.\w+\s*\("


def _read(f: Path) -> str:
    try:
        return f.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


def is_legacy(text: str) -> bool:
    return (pm.GPT_MARK in text or GENERATED_2025 in text) and not pm.has_mark(text)


def read_keep(lib: Path) -> set[str]:
    f = lib / KEEP_REL
    out = set()
    for line in _read(f).splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            out.add(line)
    return out


def hand_tuned_paths(lib_root: Path) -> set[Path]:
    """Files whose 25.09 version modified the generated ATC model (one git call)."""
    try:
        r = subprocess.run(["git", "-C", str(lib_root), "grep", "-l", "-P", _HAND_TUNED, pm.REV_2509,
                            "--", "Pharmacolibrary/Drugs"], capture_output=True, text=True)
    except OSError:
        return set()
    return {lib_root / line.split(":", 1)[1] for line in r.stdout.splitlines() if ":" in line}


def _own_variant(f: Path) -> bool:
    d = pm.default_name(f.parent)
    return not (f.stem == d or re.fullmatch(re.escape(d) + r"_\d+", f.stem))


def plan(lib_root: Path) -> dict:
    """{remove: [Path], kept: [(Path, reason)], other: int} — reads only."""
    lib = lib_root / "Pharmacolibrary"
    keep_names = read_keep(lib)
    tuned = hand_tuned_paths(lib_root)
    cand: dict[Path, str] = {}                 # legacy file → 'L5.Name'
    kept: list[tuple[Path, str]] = []
    stay: list[Path] = []                      # every other class file of the library
    for f in sorted(lib.rglob("*.mo")):
        rel = f.relative_to(lib).parts
        if rel[0] == "Drugs" and len(rel) > 1 and rel[1] in _SKIP_DIRS:
            continue
        if rel[0] != "Drugs" or f.name == "package.mo" or not is_legacy(_read(f)):
            stay.append(f)
            continue
        path = pm.modelica_path(lib_root, f)
        key = f"{f.parent.name}.{f.stem}"
        if path in keep_names or key in keep_names:
            kept.append((f, "keep-list"))
        elif f in tuned:
            kept.append((f, "hand-tuned in 25.09"))
        elif pm.hand_revised(_read(f)):
            kept.append((f, "revised by hand"))
        elif _own_variant(f):
            kept.append((f, "own variant name"))
        else:
            cand[f] = key
            continue
        stay.append(f)
    # a class that stays and names a candidate keeps it; a kept candidate may keep another
    by_key = {k: f for f, k in cand.items()}
    by_dir: dict[Path, list[Path]] = {}
    for f in cand:
        by_dir.setdefault(f.parent, []).append(f)
    dotted = re.compile(r"\b\w+(?:\.\w+)+")
    todo = list(stay)
    while todo:
        f = todo.pop()
        text = _read(f)
        hits = set()
        for m in dotted.finditer(text):         # every adjacent pair of a dotted name
            parts = m.group(0).split(".")
            for a_, b_ in zip(parts, parts[1:]):
                c = by_key.get(f"{a_}.{b_}")
                if c is not None and c in cand:
                    hits.add(c)
        for c in by_dir.get(f.parent, []):     # a bare name from inside the same package
            if c in cand and c != f and re.search(rf"\bextends\s+{re.escape(c.stem)}\b", text):
                hits.add(c)
        for c in hits:
            del cand[c]
            kept.append((c, f"referenced by {pm.modelica_path(lib_root, f)}"))
            todo.append(c)
    return {"remove": sorted(cand), "kept": sorted(kept), "other": len(stay) - len(kept)}


def apply(lib_root: Path, remove: list[Path], *, dry_run: bool) -> list[Path]:
    """Delete the files, fix each package.order, remove the packages left empty."""
    lib = lib_root / "Pharmacolibrary"
    gone = set(remove)
    pruned: list[Path] = []
    for d in sorted({f.parent for f in remove}):
        if not dry_run:
            for f in [f for f in remove if f.parent == d]:
                f.unlink()
        left = [p for p in d.glob("*.mo") if p.name != "package.mo" and p not in gone]
        if left:
            if not dry_run:
                pm._order(d, [pm.default_name(d)], set())
        else:
            pruned += pm.prune_empty(lib, d, gone, dry_run=dry_run)
    return pruned


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--lib", required=True)
    ap.add_argument("--apply", action="store_true", help="remove (default: report only)")
    ap.add_argument("--list", action="store_true", help="print every model to remove")
    ap.add_argument("--report", help="write the full plan (remove / kept with reason) to this file")
    a = ap.parse_args()
    lib_root = Path(a.lib).expanduser()
    if not (lib_root / "Pharmacolibrary" / "package.mo").is_file():
        ap.error(f"no Pharmacolibrary/package.mo under {lib_root}")
    p = plan(lib_root)
    pruned = apply(lib_root, p["remove"], dry_run=not a.apply)
    mp = lambda f: pm.modelica_path(lib_root, f)
    if a.list:
        for f in p["remove"]:
            print("remove", mp(f))
    print(f"kept legacy models: {len(p['kept'])}")
    for f, why in p["kept"]:
        print(f"  keep {mp(f)}  [{why}]")
    reasons = Counter(re.sub(r"referenced by .*", "referenced", w) for _, w in p["kept"])
    l3 = sum(1 for d in pruned if not pm._L5_NAME.match(d.name))
    if a.report:
        Path(a.report).write_text(
            "".join(f"remove\t{mp(f)}\n" for f in p["remove"])
            + "".join(f"keep\t{mp(f)}\t{w}\n" for f, w in p["kept"])
            + "".join(f"package\t{mp(d)}\n" for d in pruned), encoding="utf-8")
    print(f"TOTAL legacy models removed {len(p['remove'])}, kept {len(p['kept'])} {dict(reasons)}; "
          f"empty packages removed {len(pruned)} ({l3} above level 5)"
          + ("" if a.apply else " (dry run)"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
