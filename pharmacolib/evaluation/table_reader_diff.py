#!/usr/bin/env python3
"""How a change to pk.table_semantics reads the knowledge base's tables, against a git ref.

Every TEI table and table export (*_table_*.json) of the selected drugs is read twice — by
pk/table_semantics.py as it is at --base (default origin/master) and as it is in the working
tree — and every table whose header rows, cell statistics, values or quality flags differ is
printed, old -> new: header rows, quality flags, statistic counts, the first estimates.
Read-only: it never writes to the knowledge base.

Reading a table's facts is slow (seconds for a large one). --prefilter headers reads in full
only the tables a header change can affect — a percentile in the text, a header row shorter
than the grid, or a row under a header spanning several columns — and is exact for changes
to header reading only; without it every table is read.

  python -m pharmacolib.evaluation.table_reader_diff --source dbs --prefilter headers --jobs 12 \\
      --out /tmp/table_diff
  python -m pharmacolib.evaluation.table_reader_diff --drug tolvaptan --base 26738ca5

One <drug>.out per drug in --out (a drug whose file ends with its summary line is done; rerun
skips it), and a total at the end.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import subprocess
import sys
import tempfile
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
TS = "pharmacolib/pk/table_semantics.py"
NS = {"tei": "http://www.tei-c.org/ns/1.0"}
XID = "{http://www.w3.org/XML/1998/namespace}id"
DONE = " read differently"

_mods: dict = {}


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(f"pharmacolib.pk.{name}", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _init(base_file: str, prefilter: str | None) -> None:
    from pharmacolib.pk import scholarv2 as v2, table_semantics as new
    _mods.update(old=_load("_table_semantics_base", Path(base_file)), new=new, prefilter=prefilter,
                 kw=dict(label_score=v2._table_label_score, parse_cell=v2._parse_numeric_cell))


def _tables(mod, d: Path):
    from lxml import etree
    ex = d / "extracted"
    for tei in sorted(ex.glob("*_extracted.tei.xml")) if ex.is_dir() else []:
        try:
            root = etree.parse(str(tei)).getroot()
        except (OSError, etree.XMLSyntaxError):
            continue
        for fig in root.iter("{*}figure"):
            tab = fig.find("tei:table", NS)
            if tab is None:
                continue
            head = fig.find("tei:head", NS)
            cap = "".join(head.itertext()) if head is not None else ""
            yield f"{tei.name}#{fig.get(XID)}", mod.from_xml(tab, fig.get(XID) or "", cap, "", tei.name)
    for js in sorted(ex.glob("*_table_*.json")) if ex.is_dir() else []:
        try:
            yield js.name, mod.from_export(json.loads(js.read_text(encoding="utf-8")), js.stem, js.name)
        except (OSError, ValueError):
            continue


def _header_candidate(old, t) -> bool:
    rows = t.rows
    first = next((i for i, r in enumerate(rows) if any(old.number(c) for c in r)), len(rows))
    width = max((len(r) for r in rows), default=0)
    if "ercentile" in " ".join(" ".join(r) for r in rows) + t.caption:
        return True
    for i, r in enumerate(rows[:first]):
        if len(r) < width:
            return True
        filled = {j for j, c in enumerate(r) if c.strip()}
        above = rows[i - 1] if i else []
        spanned = {j for j, c in enumerate(above) if c.strip() and (
            (j and above[j - 1] == c) or (j + 1 < len(above) and above[j + 1] == c))}
        if i and filled and filled <= spanned:
            return True
    return False


def _sig(mod, t):
    kw = _mods["kw"]
    fs = mod.facts(t, **kw)
    return (mod.header_count(t), Counter(f["statistic"] for f in fs),
            {f["source"]: (f["statistic"], f["value"]) for f in fs}, mod.quality(t, **kw))


def diff_drug(args: tuple[str, str]) -> str:
    d, out_dir = Path(args[0]), Path(args[1])
    out = out_dir / f"{d.name}.out"
    if out.is_file() and DONE in out.read_text(encoding="utf-8"):
        return out.read_text(encoding="utf-8").strip().splitlines()[-1]
    old, new = _mods["old"], _mods["new"]
    n = cand = changed = 0
    with out.open("w", encoding="utf-8") as fh:
        for (name, t_old), (_, t_new) in zip(_tables(old, d), _tables(new, d)):
            n += 1
            if _mods["prefilter"] == "headers" and not _header_candidate(old, t_old):
                continue
            cand += 1
            try:
                a, b = _sig(old, t_old), _sig(new, t_new)
            except Exception as exc:                       # a reader crash is a finding too
                fh.write(f"\n{d.name}/{name}\n  error {type(exc).__name__}: {exc}\n")
                changed += 1
                continue
            if a[0] == b[0] and a[2] == b[2] and a[3] == b[3]:
                continue
            changed += 1
            # key=repr: an estimate cell can hold None beside text; a plain sort raised
            est = lambda s: sorted((v for st, v in s[2].values() if st == "estimate"), key=repr)
            fh.write(f"\n{d.name}/{name}\n  headers {a[0]} -> {b[0]}   quality {a[3]} -> {b[3]}\n"
                     f"  statistics {dict(a[1])} -> {dict(b[1])}\n"
                     f"  estimates  {est(a)[:12]} -> {est(b)[:12]}\n")
        line = f"{d.name}: {n} table(s), {cand} read, {changed}{DONE}"
        fh.write(f"\n{line}\n")
    return line


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--base", default="origin/master", help="git ref of the reader to compare with")
    ap.add_argument("--source", default=None, help="paths.resolve_source_dirs selector (dbs, all …)")
    ap.add_argument("--drug", action="append", default=[], help="a drug (repeatable)")
    ap.add_argument("--prefilter", choices=["headers"], default=None)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--out", required=True, help="directory for <drug>.out files")
    args = ap.parse_args()
    from pharmacolib import paths
    dirs = [paths.find_drug_dir(x) for x in args.drug] if args.drug else \
        paths.resolve_source_dirs(args.source or "dbs")
    dirs = sorted({Path(d) for d in dirs if d is not None and Path(d).is_dir()}, key=lambda p: p.name)
    base = subprocess.run(["git", "-C", str(REPO), "show", f"{args.base}:{TS}"],
                          capture_output=True, text=True, check=True).stdout
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as fh:
        fh.write(base)
    with Pool(args.jobs, initializer=_init, initargs=(fh.name, args.prefilter)) as pool:
        lines = []
        for line in pool.imap_unordered(diff_drug, [(str(d), str(out_dir)) for d in dirs]):
            print(line, flush=True)
            lines.append(line)
    tot = [sum(int(x.split()[i]) for x in lines) for i in (1, 3, 5)]
    print(f"\n{len(lines)} drug(s): {tot[0]} table(s), {tot[1]} read, {tot[2]}{DONE}")
    Path(fh.name).unlink(missing_ok=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
