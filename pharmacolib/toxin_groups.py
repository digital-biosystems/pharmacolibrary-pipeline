"""
toxin_groups.py — partition the T3DB toxin store into runnable groups ("tg-" groups).

The toxin analogue of drug_groups.py, and it exists for the same reason: 3,575 toxins is
months of wall clock in one unrestartable run, so the corpus is cut into units that finish in
hours, run independently and in parallel, and are named after the territory they cover so a
failing run says what it was working on.

GRAIN — why not "the toxin ATC"
    There isn't one. A toxin has no single-valued hierarchical code; T3DB gives `categories`,
    a MULTI-valued list of 17 values that is heavily skewed — 'Synthetic Toxin' alone covers
    2,651 of 3,575 and would swallow the corpus. So the grain is constructed: each toxin is
    assigned ONE primary category by the specificity order below, most specific first, so the
    near-universal buckets only catch what nothing sharper claims. That yields 13 populated
    buckets, chunked into ~124 groups of <=30.

    The order is a judgement about which label best describes a compound that carries several:
    a pesticide that is also an industrial chemical and synthetic is grouped as a pesticide.

THE TOXIN STORE IS AUTHORITATIVE HERE
    781 toxins ALSO exist as drug_* directories. A tg-* group always resolves to
    knowledgebase/toxins/toxin_*, never to the drug copy, so a group's data lives under one
    root. The cost is deliberate: literature already fetched under drugs_non_atc for those 781
    is not reused. run-group.sh sets PHARMACOLIB_TOXIN_MODE=1 so the pipeline's
    find_drug_dir() resolves to the toxin store for the whole run.

    python -m pharmacolib.toxin_groups --build
    python -m pharmacolib.toxin_groups --list
    python -m pharmacolib.toxin_groups --show tg-PEST-1
    python -m pharmacolib.toxin_groups --emit-scripts
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import yaml

from pharmacolib import paths

REGISTRY = paths.INPUTS / "toxin_groups.yaml"
SCRIPTS_DIR = paths.REPO_ROOT / "scripts" / "runs" / "tg"
MIN_SIZE, MAX_SIZE = 15, 30

# (T3DB category, short label). MOST SPECIFIC FIRST — the first match wins, so the broad
# buckets at the bottom only take what nothing sharper claims.
CATEGORY_PRIORITY: list[tuple[str, str]] = [
    ("Polychlorinated Biphenyl", "PCB"),
    ("Uremic Toxin", "UREM"),
    ("Cigarette Toxin", "CIG"),
    ("Bacterial Toxin", "BACT"),
    ("Fungal Toxin", "FUNG"),
    ("Plant Toxin", "PLANT"),
    ("Animal Toxin", "ANIM"),
    ("Protein", "PROT"),
    ("Pesticide", "PEST"),
    ("Food Toxin", "FOOD"),
    ("Household Toxin", "HOUS"),
    ("Airborne Pollutant", "AIR"),
    ("Pollutant", "POLL"),
    ("Industrial/Workplace Toxin", "IND"),
    ("Drug", "DRUG"),
    ("Natural Toxin", "NAT"),
    ("Synthetic Toxin", "SYN"),
]
_UNCLASSIFIED = "MISC"


def _categories(manifest: dict) -> list[str]:
    c = (manifest or {}).get("categories") or []
    if isinstance(c, str):
        c = [c]
    return [str(x).strip() for x in c if str(x).strip()]


def primary_label(manifest: dict) -> str:
    """The one bucket this toxin belongs to, by specificity."""
    cats = set(_categories(manifest))
    for name, short in CATEGORY_PRIORITY:
        if name in cats:
            return short
    return _UNCLASSIFIED


def _chunks(items: list[str], max_size: int) -> list[list[str]]:
    """Split into BALANCED chunks of at most max_size (43 -> 22+21, never 30+13)."""
    if len(items) <= max_size:
        return [items]
    n = -(-len(items) // max_size)          # ceil: fewest chunks that respect the cap
    # Spread the remainder one item at a time instead of filling chunks to max_size and
    # leaving the tail short: 730 into 25 becomes 5x30 + 20x29, not 24x30 + 1x10. A stunted
    # last group finishes hours before its siblings and skews any per-group comparison.
    base, extra = divmod(len(items), n)
    out, i = [], 0
    for k in range(n):
        take = base + (1 if k < extra else 0)
        out.append(items[i:i + take])
        i += take
    return out


def build(min_size: int = MIN_SIZE, max_size: int = MAX_SIZE) -> dict:
    """Scan the toxin store and return {label: {category, toxins}}."""
    buckets: dict[str, list[str]] = {}
    for d in paths.iter_toxin_dirs():
        mp = d / "manifest.yaml"
        try:
            m = yaml.safe_load(mp.read_text(encoding="utf-8")) or {} if mp.is_file() else {}
        except (OSError, yaml.YAMLError):
            m = {}
        buckets.setdefault(primary_label(m), []).append(d.name[len("toxin_"):])

    # A bucket under min_size is folded into another bucket rather than run as a stunted group
    # (tg-NAT held ONE toxin: a whole run's fixed cost — host claim, prefetch, engineer,
    # reviewer, findings — for one compound). The host is the smallest bucket that stays
    # within max_size after the merge, so a fold never forces a host into an extra chunk; the
    # label carries "+<n folded buckets>" like dg-A07F+1, and the category names every member
    # bucket. A bucket with no host that fits stays a group of its own.
    full_of = {s: n for n, s in CATEGORY_PRIORITY}
    cats: dict[str, list[str]] = {s: [full_of.get(s, _UNCLASSIFIED)] for s in buckets}
    folded: dict[str, int] = {}
    for short in sorted(buckets, key=lambda s: len(buckets[s])):
        names = buckets.get(short)
        if names is None or len(names) >= min_size:
            continue
        hosts = sorted((s for s in buckets if s != short
                        and len(buckets[s]) + len(names) <= max_size),
                       key=lambda s: len(buckets[s]))
        if not hosts:
            continue
        host = hosts[0]
        buckets[host].extend(buckets.pop(short))
        cats[host].extend(cats.pop(short))
        folded[host] = folded.get(host, 0) + 1 + folded.pop(short, 0)

    reg: dict[str, dict] = {}
    for short, names in sorted(buckets.items()):
        names.sort()
        parts = _chunks(names, max_size)
        full = " + ".join(cats[short])
        base = f"tg-{short}" + (f"+{folded[short]}" if folded.get(short) else "")
        for i, part in enumerate(parts, start=1):
            label = base if len(parts) == 1 else f"{base}-{i}"
            reg[label] = {"category": full, "toxins": part}
    return reg


def load() -> dict:
    if not REGISTRY.is_file():
        return {}
    try:
        return yaml.safe_load(REGISTRY.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def group_toxins(label: str) -> list[str]:
    reg = load()
    if label not in reg:
        raise ValueError(f"unknown toxin group {label!r} — see "
                         "`python -m pharmacolib.toxin_groups --list`")
    return list(reg[label].get("toxins") or [])


def group_dirs(label: str) -> list[Path]:
    """The toxin_* directories of a group. Always the toxin store, never a drug copy."""
    return [paths.TOXINS / f"toxin_{n}" for n in group_toxins(label)]


_WRAPPER = """#!/usr/bin/env bash
# {label}: {n} toxin(s), category {cat}
# Generated by `python -m pharmacolib.toxin_groups --emit-scripts`; edit run-group.sh.
exec "$(dirname -- "$(readlink -f -- "${{BASH_SOURCE[0]}}")")/run-group.sh" {label} "$@"
"""


def emit_scripts(reg: dict, dest: Path = SCRIPTS_DIR) -> int:
    """One thin wrapper per group next to run-group.sh, so a group can be started, spotted in
    `ps` and re-attached BY NAME — the same contract as the dg-* wrappers."""
    dest.mkdir(parents=True, exist_ok=True)
    keep = set()
    for label, g in sorted(reg.items()):
        f = dest / f"{label}.sh"
        f.write_text(_WRAPPER.format(label=label, n=len(g.get("toxins") or []),
                                     cat=g.get("category", "?")), encoding="utf-8")
        f.chmod(0o755)
        keep.add(f.name)
    stale = [f for f in dest.glob("tg-*.sh") if f.name not in keep]
    for f in stale:
        f.unlink()
    if stale:
        print(f"[toxin_groups] removed {len(stale)} stale wrapper(s)")
    return len(reg)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true", help="rebuild the registry from the store")
    ap.add_argument("--min", type=int, default=MIN_SIZE)
    ap.add_argument("--max", type=int, default=MAX_SIZE)
    ap.add_argument("--out", type=Path, default=REGISTRY)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--show", metavar="LABEL")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--emit-scripts", action="store_true")
    args = ap.parse_args()

    if args.build:
        reg = build(args.min, args.max)
        sizes = [len(g["toxins"]) for g in reg.values()]
        print(f"[toxin_groups] {len(reg)} group(s), {sum(sizes)} toxin(s), "
              f"sizes {min(sizes)}-{max(sizes)}")
        if args.dry_run:
            return
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(yaml.dump(reg, allow_unicode=True, sort_keys=True,
                                      default_flow_style=False), encoding="utf-8")
        print(f"[toxin_groups] wrote {args.out}")
        return

    if args.emit_scripts:
        print(f"[toxin_groups] {emit_scripts(load())} wrapper(s) → {SCRIPTS_DIR}")
        return

    if args.show:
        for n in group_toxins(args.show):
            print(n)
        return

    reg = load()
    for label, g in sorted(reg.items()):
        print(f"{label:<16} {len(g.get('toxins') or []):>4}  {g.get('category','')}")
    if args.list and not reg:
        print("(registry empty — run --build)")


if __name__ == "__main__":
    main()
