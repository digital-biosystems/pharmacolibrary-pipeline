#!/usr/bin/env python3
"""
drug_groups.py — partition the ATC drugs of the KB into runnable groups ("dg-" groups).

A full-corpus run is not restartable in practice: 5,000+ drugs at ~28 min each is months of
wall clock, and any failure costs the whole run. These groups cut it into units that finish in
hours, can be run independently and in parallel, and are named after the ATC territory they
cover so a failing run says what it was working on.

GRAIN: ATC level 3 (pharmacological subgroup, e.g. C09A). Measured on this KB, L3 holds a
median of 13 drugs per class — already about the size wanted — while L2 (median 40) is too
coarse and L4 (median 4) too fine.

RULES, applied in order:
  1. an L3 class larger than *max_size* is split into BALANCED chunks (43 → 22+21, never 40+3);
  2. an L3 class of *min_size*..*max_size* becomes a group on its own;
  3. a class below *min_size* merges FORWARD into the following classes until the run reaches
     *min_size*, staying inside the same ATC level 2 first and then the same level 1; a trailing
     run that never reaches *min_size* is appended to the previous group of its level 1 rather
     than shipped as a stub.

LABELS:
  dg-C09A      one L3 class
  dg-A01A-1    balanced chunk 1 of an oversized class (…-2, …-3)
  dg-A07B+1    that class plus the 1 neighbouring small class merged into it

A drug's PRIMARY (alphabetically first) ATC code decides its home, so every drug lands in
exactly one group — asserted at build time, together with label uniqueness.

The registry (data/inputs/drug_groups.yaml) is the definition; the label is only a name. It is
tracked, so a run is reproducible even as the KB grows — rebuild it deliberately, not implicitly.

Usage:
  python -m pharmacolib.drug_groups --build           # rebuild the registry
  python -m pharmacolib.drug_groups --list            # label, size, ATC codes
  python -m pharmacolib.drug_groups --show dg-C09A    # the drugs in one group
  python -m pharmacolib.pk.scholar_agent_set --source dg-C09A   # run one group
"""
from __future__ import annotations

import argparse
import collections
import math
import statistics
from datetime import date
from pathlib import Path

import yaml

from pharmacolib import paths

REGISTRY = paths.INPUTS / "drug_groups.yaml"
# re-run lists: 'dg-RX-…' labels over drugs that already have a group (see group_drugs)
RERUN_REGISTRY = paths.INPUTS / "drug_groups_rerun.yaml"
MIN_SIZE, MAX_SIZE = 8, 16          # ≈6 h per group at the measured 28 min/drug
PREFIX = "dg-"


def _atc_index() -> dict:
    """{L3 code: [drug slugs]} — a drug's primary (first) ATC code decides its home."""
    byl3: dict = collections.defaultdict(list)
    for d in paths.iter_drug_dirs():
        m = d / "manifest.yaml"
        if not m.is_file():
            continue
        try:
            y = yaml.safe_load(m.read_text(encoding="utf-8")) or {}
        except Exception:
            continue
        atcs = sorted(str(c).strip() for c in (y.get("atc_codes") or []) if c)
        if atcs and len(atcs[0]) >= 4:
            byl3[atcs[0][:4]].append(d.name[len("drug_"):])
    return {k: sorted(v) for k, v in sorted(byl3.items())}


def _chunks(drugs: list, max_size: int) -> list[list]:
    n = math.ceil(len(drugs) / max_size)
    size = math.ceil(len(drugs) / n)
    return [drugs[i:i + size] for i in range(0, len(drugs), size)]


def build_groups(min_size: int = MIN_SIZE, max_size: int = MAX_SIZE,
                 byl3: dict | None = None) -> list[dict]:
    """The partition. Returns [{label, codes, drugs}] covering every ATC drug exactly once."""
    byl3 = byl3 if byl3 is not None else _atc_index()
    groups: list[dict] = []
    pend_codes: list[str] = []
    pend_drugs: list[str] = []

    def ship():
        if pend_drugs:
            groups.append({"codes": list(pend_codes), "drugs": list(pend_drugs)})
        pend_codes.clear(); pend_drugs.clear()

    def absorb(l1: str) -> bool:
        """Append a too-small trailing run to the previous group of the same ATC level 1 — but
        only while that group stays within *max_size*. The size ceiling is the whole point of
        the partition (it is what bounds a group's wall time), so an oversized group is a worse
        outcome than a slightly undersized one: if nothing can take the run, it ships as is."""
        for g in reversed(groups):
            if g["codes"][0][0] != l1:
                continue
            if len(g["drugs"]) + len(pend_drugs) > max_size:
                return False
            g["codes"] += pend_codes
            g["drugs"] += pend_drugs
            pend_codes.clear(); pend_drugs.clear()
            return True
        return False

    codes = list(byl3)
    for i, code in enumerate(codes):
        drugs = byl3[code]
        prev = codes[i - 1] if i else None
        if pend_codes and prev and prev[0] != code[0]:       # never merge across level 1
            if len(pend_drugs) >= min_size or not absorb(prev[0]):
                ship()
        if len(drugs) > max_size:
            if pend_drugs and not absorb(code[0]):
                ship()
            for ch in _chunks(drugs, max_size):
                groups.append({"codes": [code], "drugs": ch, "chunked": True})
            continue
        if pend_drugs and len(pend_drugs) + len(drugs) > max_size:
            # Adding this class would break the ceiling: settle the run first (undersized is
            # acceptable, oversized is not) and start a fresh one with this class.
            if not absorb(code[0]):
                ship()
        pend_codes.append(code)
        pend_drugs.extend(drugs)
        if len(pend_drugs) >= min_size:
            ship()
    if pend_drugs and not absorb(pend_codes[0][0]):
        ship()

    seen: collections.Counter = collections.Counter()
    for g in groups:
        base = g["codes"][0]
        if g.pop("chunked", False):
            seen[base] += 1
            g["label"] = f"{PREFIX}{base}-{seen[base]}"
        else:
            extra = len(g["codes"]) - 1
            g["label"] = f"{PREFIX}{base}+{extra}" if extra else f"{PREFIX}{base}"

    for g in groups:
        if len(g["drugs"]) < min_size:
            g["undersized"] = True          # a class with no neighbour left to merge into

    total_in = sum(len(v) for v in byl3.values())
    total_out = sum(len(g["drugs"]) for g in groups)
    assert total_in == total_out, f"drug lost: {total_in} in, {total_out} out"
    assert len({g["label"] for g in groups}) == len(groups), "duplicate group label"
    assert len({d for g in groups for d in g["drugs"]}) == total_out, "drug in two groups"
    return groups


def write_registry(groups: list[dict], path: Path = REGISTRY,
                   min_size: int = MIN_SIZE, max_size: int = MAX_SIZE) -> Path:
    payload = {}
    for g in groups:
        entry = {"atc": g["codes"], "drugs": g["drugs"]}
        if g.get("undersized"):
            entry["undersized"] = True      # below the target floor; nothing left to merge with
        payload[g["label"]] = entry
    sizes = sorted(len(g["drugs"]) for g in groups)
    header = (
        f"# drug_groups.yaml — ATC-derived run groups. GENERATED by "
        f"pharmacolib.drug_groups --build; edit that, not this.\n"
        f"# {len(groups)} groups over {sum(sizes)} ATC drugs, target {min_size}-{max_size} "
        f"(min={sizes[0]} median={statistics.median(sizes):.0f} max={sizes[-1]}), "
        f"built {date.today().isoformat()}.\n"
        f"# The label is a NAME; this file is the definition. Membership is pinned here so a run\n"
        f"# stays reproducible as the KB grows — rebuild deliberately.\n")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(header + yaml.safe_dump(payload, sort_keys=True, allow_unicode=True,
                                            default_flow_style=False), encoding="utf-8")
    return path


def load_registry(path: Path = REGISTRY) -> dict:
    if not path.is_file():
        return {}
    return yaml.safe_load(path.read_text(encoding="utf-8")) or {}


def group_drugs(label: str) -> list[str]:
    """Drug slugs of one group. Accepts the label with or without the 'dg-' prefix.

    A label missing from the partition is looked up in RERUN_REGISTRY: ad-hoc re-run lists
    (e.g. the drugs whose open-access PDFs arrived after their group ran) that go through
    run-group.sh like any group without joining the partition (--list, --emit-scripts and
    --build never see them)."""
    reg = load_registry()
    rerun = load_registry(RERUN_REGISTRY)
    for cand in (label, f"{PREFIX}{label}"):
        if cand in reg:
            return list((reg[cand] or {}).get("drugs") or [])
        if cand in rerun:
            return list((rerun[cand] or {}).get("drugs") or [])
    raise ValueError(f"unknown drug group {label!r} — see "
                     f"`python -m pharmacolib.drug_groups --list`")


def group_dirs(label: str) -> list[Path]:
    """Existing drug directories of one group (missing ones are skipped, not invented)."""
    out = []
    for name in group_drugs(label):
        d = paths.find_drug_dir_fuzzy(name) or paths.find_drug_dir(name)
        if d and d.is_dir():
            out.append(d)
    return out


SCRIPTS_DIR = paths.REPO_ROOT / "scripts" / "runs" / "dg"

_WRAPPER = """#!/usr/bin/env bash
# {label} — {n} drug(s): {atc}
# Generated by `python -m pharmacolib.drug_groups --emit-scripts`; edit run-group.sh.
exec "$(dirname -- "$(readlink -f -- "${{BASH_SOURCE[0]}}")")/run-group.sh" {label} "$@"
"""


def emit_scripts(groups: list[dict], dest: Path = SCRIPTS_DIR) -> int:
    """One thin wrapper per group next to run-group.sh, so a group can be started, spotted in
    `ps` and re-attached BY NAME. All the logic lives in run-group.sh — a wrapper is one exec
    line, which is why regenerating them after a rebuild is safe."""
    dest.mkdir(parents=True, exist_ok=True)
    keep = set()
    for g in groups:
        f = dest / f"{g['label']}.sh"
        f.write_text(_WRAPPER.format(label=g["label"], n=len(g["drugs"]),
                                     atc=",".join(g["codes"])), encoding="utf-8")
        f.chmod(0o755)
        keep.add(f.name)
    # a label that no longer exists would otherwise keep running a group the registry dropped
    stale = [f for f in dest.glob("dg-*.sh") if f.name not in keep]
    for f in stale:
        f.unlink()
    if stale:
        print(f"[groups] removed {len(stale)} stale wrapper(s)")
    return len(groups)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true", help="rebuild the registry from the KB")
    ap.add_argument("--min", type=int, default=MIN_SIZE, help=f"minimum drugs per group (default {MIN_SIZE})")
    ap.add_argument("--max", type=int, default=MAX_SIZE, help=f"maximum drugs per group (default {MAX_SIZE})")
    ap.add_argument("--out", help=f"registry path (default {REGISTRY})")
    ap.add_argument("--list", action="store_true", help="list the groups in the registry")
    ap.add_argument("--show", metavar="LABEL", help="print one group's drugs")
    ap.add_argument("--dry-run", action="store_true", help="--build without writing the registry")
    ap.add_argument("--emit-scripts", action="store_true",
                    help=f"(re)generate the per-group run wrappers in {SCRIPTS_DIR}")
    args = ap.parse_args()

    if args.show:
        try:
            drugs = group_drugs(args.show)
        except ValueError:
            # a curated panel (dbs, dph, ddd, dse, dn1 …) is runnable by run-group.sh too, which
            # prints the set with --show under `set -e` — an unknown label must not abort it
            drugs = [paths.entity_name(d) for d in paths.resolve_source_dirs(args.show)]
        print(f"{args.show}: {len(drugs)} drug(s)")
        for d in drugs:
            print(f"  {d}")
        return
    if args.list:
        reg = load_registry()
        if not reg:
            print(f"no registry at {REGISTRY} — run --build")
            return
        for label, g in sorted(reg.items()):
            print(f"  {label:14} {len(g.get('drugs') or []):3} drugs  "
                  f"[{','.join(g.get('atc') or [])}]")
        sizes = sorted(len(g.get("drugs") or []) for g in reg.values())
        print(f"\n{len(reg)} groups | {sum(sizes)} drugs | size min={sizes[0]} "
              f"median={statistics.median(sizes):.0f} max={sizes[-1]}")
        return
    if args.emit_scripts and not args.build:
        reg = load_registry()
        if not reg:
            ap.error(f"no registry at {REGISTRY} — run --build first")
        groups = [{"label": lab, "codes": g.get("atc") or [], "drugs": g.get("drugs") or []}
                  for lab, g in sorted(reg.items())]
        print(f"[groups] {emit_scripts(groups)} wrapper(s) → {SCRIPTS_DIR}")
        return
    if not args.build:
        ap.error("give --build, --list, --show or --emit-scripts")

    groups = build_groups(args.min, args.max)
    sizes = sorted(len(g["drugs"]) for g in groups)
    print(f"[groups] {len(groups)} group(s) over {sum(sizes)} ATC drug(s) "
          f"(target {args.min}-{args.max}): min={sizes[0]} median={statistics.median(sizes):.0f} "
          f"p90={sizes[int(.9 * len(sizes))]} max={sizes[-1]}")
    print(f"[groups] estimated wall time at 28 min/drug: median "
          f"{statistics.median(sizes) * 28 / 60:.1f} h, largest {sizes[-1] * 28 / 60:.1f} h, "
          f"whole corpus {sum(sizes) * 28 / 60:.0f} h")
    if args.dry_run:
        for g in groups[:10]:
            print(f"   {g['label']:14} {len(g['drugs']):3}  [{','.join(g['codes'])}]")
        print("   … (--dry-run: registry not written)")
        return
    p = write_registry(groups, Path(args.out) if args.out else REGISTRY, args.min, args.max)
    print(f"[groups] registry → {p}")
    if args.emit_scripts:
        print(f"[groups] {emit_scripts(groups)} wrapper(s) → {SCRIPTS_DIR}")


if __name__ == "__main__":
    main()
