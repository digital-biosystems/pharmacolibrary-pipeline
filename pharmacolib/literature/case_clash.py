#!/usr/bin/env python3
"""
literature/case_clash.py — paper stems that differ only in case, renamed apart.

Stems are '{first author word}_{year}', so 'de Boer 1991' and 'De Vries 1991' became
de_1991 and De_1991 — two papers, two sets of files, fine on this VM's ext4 and ONE file on a
case-insensitive filesystem (a shared folder the knowledgebase may live on): there the
second paper overwrites the first. literature.download now assigns slots case-insensitively;
this renames the pairs already in the KB.

For each pair the variant that is not all-lowercase ('De_1991', 'DE_2024') moves to the first
free slot '{stem}_{n}' — free in every case — and every file or directory of the drug named
after it (papers/, extracted/, models/ …) is renamed. References inside the drug's text files
(the stage caches key papers by stem) are rewritten on a word boundary, case-sensitively, so
'de_1991' and 'de_1991_2' are untouched. PDFs and TEI are not rewritten — they do not name
their own stem.

    python -m pharmacolib.literature.case_clash            # dry run: what would move
    python -m pharmacolib.literature.case_clash --apply
"""
from __future__ import annotations

import argparse
import re
from collections import defaultdict
from pathlib import Path

from pharmacolib import paths

TEXT_SUFFIXES = {".yaml", ".yml", ".json", ".md", ".txt", ".csv", ".tsv", ".py", ".m", ".mo"}
SKIP_TEXT = {"_extracted.txt"}           # the paper's own text: it does not name its stem
_STEM_FILE = re.compile(r"^(.+?_\d{4}(?:_\d+)?)(?=[._])")


def _stems_in(d: Path) -> set[str]:
    out = set()
    for sub in ("papers", "extracted"):
        p = d / sub
        if p.is_dir():
            for f in p.iterdir():
                m = _STEM_FILE.match(f.name)
                if m and not f.name.startswith("_"):
                    out.add(m.group(1))
    return out


def clashes(d: Path) -> list[tuple[str, str]]:
    """(keep, rename) for each pair of stems equal but for case."""
    by = defaultdict(set)
    for s in _stems_in(d):
        by[s.lower()].add(s)
    pairs = []
    for _, variants in sorted(by.items()):
        if len(variants) < 2:
            continue
        vs = sorted(variants, key=lambda s: (s != s.lower(), s))   # all-lowercase first
        for other in vs[1:]:
            pairs.append((vs[0], other))
    return pairs


def _free_stem(d: Path, stem: str) -> str:
    taken = {s.lower() for s in _stems_in(d)}
    for n in range(2, 1000):
        cand = f"{stem}_{n}"
        if cand.lower() not in taken:
            return cand
    raise RuntimeError(f"no free slot for {stem} in {d}")


def plan(d: Path) -> list[tuple[str, str, list[Path]]]:
    out = []
    for _, old in clashes(d):
        new = _free_stem(d, old)
        pat = re.compile(rf"^{re.escape(old)}(?=[._])")
        files = sorted((p for p in d.rglob("*") if pat.match(p.name)), key=lambda p: -len(p.parts))
        out.append((old, new, files))
    return out


def apply(d: Path, old: str, new: str, files: list[Path]) -> int:
    for p in files:                                   # deepest first: a dir after its contents
        p.rename(p.with_name(new + p.name[len(old):]))
    ref = re.compile(rf"(?<![A-Za-z0-9]){re.escape(old)}(?![A-Za-z0-9])(?!_\d)")
    n = 0
    for f in d.rglob("*"):
        if not f.is_file() or f.suffix.lower() not in TEXT_SUFFIXES or any(f.name.endswith(s) for s in SKIP_TEXT):
            continue
        try:
            t = f.read_text(encoding="utf-8")
        except (UnicodeDecodeError, OSError):
            continue
        t2 = ref.sub(new, t)
        if t2 != t:
            f.write_text(t2, encoding="utf-8")
            n += 1
    return n


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--apply", action="store_true", help="rename and rewrite (default: dry run)")
    a = ap.parse_args()
    dirs = list(paths.iter_drug_dirs()) + list(paths.iter_toxin_dirs())
    total = 0
    for d in sorted({x.resolve() for x in dirs}):
        for old, new, files in plan(d):
            total += 1
            print(f"{d.parent.name}/{d.name}: {old} -> {new}  ({len(files)} file(s))")
            if a.apply:
                n = apply(d, old, new, files)
                print(f"    renamed {len(files)}, rewrote references in {n} text file(s)")
    print(f"{total} clash(es){'' if a.apply else ' — dry run, nothing changed'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
