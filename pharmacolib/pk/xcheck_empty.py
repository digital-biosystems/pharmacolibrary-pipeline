"""
pk/xcheck_empty.py — cross-checks whose second reader answered nothing.

Many stored cross-checks predate the 'secondary_empty' stamp: the second reader extracted
nothing for the record, every compared field carries `secondary: null`, and the verdict was
written as 'block' (disputed). On the dg groups (2026-11-13) that was 5,498 of 10,095 PD
records and 2,723 of 4,581 PGx records — many from v2's staged re-screen of PD v3 records,
which found '0/0 papers'. Silence is not disagreement (scholarv2.reader_is_empty).

    python -m pharmacolib.pk.xcheck_empty --source dg-A01A-1          # count (dry run)
    python -m pharmacolib.pk.xcheck_empty --source all --write        # re-stamp records

--write changes no cross-check file: it re-stamps each record's `cross_check` in the
interpret cache as 'unchecked' (the reliability a record with no second opinion has), keeping
the readers so the page can say who answered nothing. No model is called. The records can
then be re-read by another model:

    python -m pharmacolib.pk.crosscheck --source dg-A01A-1 --only-empty \\
        --backend einfracz --xcheck-model glm-5.3-flash
"""
from __future__ import annotations

import argparse
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarpd, scholarpgx
from pharmacolib.pk import scholarv2 as v2

# domain → (interpret cache, cross-check file)
FILES = {"pk": (v2.INTERPRET_FILE, "_xcheckv2.yaml"),
         "pd": (scholarpd.INTERPRET_FILE, scholarpd.XCHECK_FILE),
         "pgx": (scholarpgx.INTERPRET_FILE, scholarpgx.XCHECK_FILE)}

try:
    _Loader = yaml.CSafeLoader
except AttributeError:          # pragma: no cover
    _Loader = yaml.SafeLoader


def _load(f: Path) -> dict:
    if not f.is_file():
        return {}
    try:
        return yaml.load(f.read_text(encoding="utf-8"), Loader=_Loader) or {}
    except yaml.YAMLError:
        return {}


def _entry(xc: dict, key: str) -> dict:
    """The cross-check of a record: by its own key, else by its paper stem."""
    hit = xc.get(key) or xc.get(str(key).split("::")[0]) or {}
    return (hit or {}).get("cross_check") or {}


def only_empty(cc: dict) -> bool:
    """True when a cross-check ran but no reader of it answered anything."""
    if not cc:
        return False
    readers = cc.get("readers") or {}
    if readers:
        return all(v2.reader_is_empty(e) for e in readers.values())
    return v2.reader_is_empty(cc)


def empty_keys(pdir: Path, domain: str, interp: dict | None = None) -> set[str]:
    """Interpret keys of *domain* whose every second reader answered nothing."""
    icache, xfile = FILES[domain]
    interp = interp if interp is not None else _load(pdir / icache)
    xc = _load(pdir / xfile)
    return {k for k in interp if only_empty(_entry(xc, k))}


def repair_drug(drug_dir: Path, *, write: bool = False) -> dict:
    """{domain: [n_empty, n_restamped]} for one drug; --write re-stamps the interpret cache."""
    out = {}
    pdir = drug_dir / "papers"
    for domain, (icache, xfile) in FILES.items():
        f = pdir / icache
        interp = _load(f)
        if not interp:
            continue
        xc = _load(pdir / xfile)
        keys = [k for k in interp if only_empty(_entry(xc, k))]
        if not keys:
            continue
        changed = 0
        for k in keys:
            rec = interp[k]
            if not isinstance(rec, dict):
                continue
            if (rec.get("cross_check") or {}).get("reliability") == "unchecked":
                continue
            cc = _entry(xc, k)
            rec["cross_check"] = {
                "reliability": "unchecked",
                "authoritative": "primary",
                "secondary_extraction": "empty",
                "secondary_model": (cc.get("models") or {}).get("secondary"),
                "note": "second reader extracted nothing for this record — not evidence against it",
                "disagreements": [],
                "readers": cc.get("readers") or {}}
            changed += 1
        if write and changed:
            tmp = f.with_suffix(".yaml.tmp")
            tmp.write_text(yaml.safe_dump(interp, sort_keys=False, allow_unicode=True),
                           encoding="utf-8")
            tmp.replace(f)
        out[domain] = [len(keys), changed]
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all", help="a dg-*/tg-* group, a panel or 'all'")
    ap.add_argument("--drug", default=None)
    ap.add_argument("--write", action="store_true",
                    help="re-stamp the records 'unchecked' (default: count only)")
    a = ap.parse_args()
    dirs = [paths.find_drug_dir(a.drug)] if a.drug else paths.resolve_source_dirs(a.source)
    tot = {d: [0, 0] for d in FILES}
    n_drugs = 0
    for d in dirs:
        if d is None:
            continue
        got = repair_drug(d, write=a.write)
        if got:
            n_drugs += 1
            print(f"[xcheck_empty] {paths.entity_name(d)}: "
                  + ", ".join(f"{k} {v[0]} empty / {v[1]} re-stamped" for k, v in got.items()),
                  flush=True)
        for k, v in got.items():
            tot[k][0] += v[0]
            tot[k][1] += v[1]
    print(f"[xcheck_empty] {n_drugs} drug(s) · " + ", ".join(
        f"{k}: {v[0]} empty, {v[1]} {'re-stamped' if a.write else 'to re-stamp'}"
        for k, v in tot.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
