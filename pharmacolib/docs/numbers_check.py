"""docs/numbers_check.py — hold every view of the headline numbers to the same source.

Reads the pages as published (the cover README.md, pipeline.md = About, data.md) and the two
files they were built from (`data/numbers.json` live, `data/release-numbers.json` release), and
returns what disagrees. Optionally also the research dataset's own README.md (the Zenodo text).

  python scripts/check-numbers.py [--docs-dir DIR] [--zenodo-readme PATH] [--same-snapshot] [--kb]

`--same-snapshot` additionally requires the live drugs column to equal the release column (use
it when the docs and the release were built from the same knowledge base state). `--kb` also
lists every drug or toxin of the KB that has records but no page: without a page its records are
not in the live numbers (this was the whole difference between the website and the release at
rc8: one drug and six toxins).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from pharmacolib import release_numbers as rn
from pharmacolib.docs import numbers_view as nv

ADDITIVE = ("drugs", "pk", "pd", "pgx", "parameters", "pk_rejected", "pd_rejected", "pgx_rejected",
            "models", "drugs_with_models")        # a drug or toxin is in one scope only


def _read(p: Path) -> str | None:
    try:
        return p.read_text(encoding="utf-8")
    except OSError:
        return None


def missing_pages(docs_dir: Path) -> list[str]:
    """Drug and toxin folders of the knowledge base that hold at least one interpreted record but
    have no entry in the website's index (no page): their records are missing from the live
    numbers. A walk over the whole KB (about a minute)."""
    from pharmacolib import paths
    from pharmacolib.docs.nav import read_index_store
    from pharmacolib.pk.report_extraction import _load
    have = {str(e.get("dir") or k) for k, e in read_index_store(Path(docs_dir)).items()}
    out = []
    for d in list(paths.resolve_source_dirs("all")) + list(paths.iter_toxin_dirs()):
        if d.name in have:
            continue
        p = d / "papers"
        n = sum(len(_load(p / f) or {}) for f in ("_interpretv2.yaml", "_interpretpd.yaml",
                                                   "_interpretpgx.yaml", "_curatedv2.yaml")
                if (p / f).is_file())
        if n:
            out.append(f"{d.name}: {n} record(s) and no page")
    return out


def check(docs_dir: Path, zenodo_readme: Path | None = None, same_snapshot: bool = False,
          kb: bool = False) -> list[str]:
    docs_dir = Path(docs_dir)
    bad: list[str] = []
    if kb:
        bad += [f"no page: {m}" for m in missing_pages(docs_dir)]
    try:
        live = json.loads((docs_dir / "data" / nv.NUMBERS_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return [f"data/{nv.NUMBERS_FILE} is missing: the cover has not been built with the numbers table"]
    release = nv.load_release(docs_dir)
    rel = rn.flat_release(release["numbers"]) if release else None
    labels = dict(rn.ROWS)

    # additivity of the live numbers themselves
    for k in ADDITIVE:
        a, b, t = live["drugs"][k], live["toxins"][k], live["total"][k]
        if None not in (a, b, t) and a + b != t:
            bad.append(f"numbers.json {k}: drugs {a} + toxins {b} != total {t}")
    pa, pb, pt = (live[s]["papers"] for s in ("drugs", "toxins", "total"))
    if None not in (pa, pb, pt) and not max(pa, pb) <= pt <= pa + pb:
        bad.append(f"numbers.json papers: total {pt} outside [{max(pa, pb)}, {pa + pb}]")

    def cmp(where, label, key, got, want):
        if got != want:
            bad.append(f"{where} {label}: shows {got}, source has {want}")

    # cover table and tiles
    cover = _read(docs_dir / "README.md") or ""
    t = nv.parse_table(cover, nv.COVER_HEAD)
    if t is None:
        bad.append("cover: the counted-records table is missing")
    else:
        for k, label in rn.ROWS:
            row = t.get(label)
            if row is None:
                bad.append(f"cover: row {label!r} missing")
                continue
            for s, got in zip(("drugs", "toxins", "total"), row):
                cmp("cover", f"{label} ({s})", k, got, live[s][k])
    tiles = re.findall(r"<i>([^<]*)</i><b>([^<]*)</b>", cover)
    tile = {name: val for name, val in tiles}
    def num(x):
        return [int(n.replace(",", "")) for n in re.findall(r"\d[\d,]*", x or "")]
    tot = live["total"]
    want = {"Drugs and toxins with records": [tot["drugs"]],
            "popPK · PD · PGx records": [tot["pk"], tot["pd"], tot["pgx"]],
            "Papers behind the records": [tot["papers"]],
            "Parameter values": [tot["parameters"]]}
    for name, w in want.items():
        if name not in tile:
            bad.append(f"cover tile {name!r} missing")
        else:
            cmp("cover tile", name, None, num(tile[name]), [x for x in w if x is not None])

    # About
    about = _read(docs_dir / "pipeline.md") or ""
    ab = nv.parse_table(about, nv.ABOUT_HEAD)
    if ab is None:
        bad.append("About: the numbers table is missing")
    else:
        for k, label in rn.ROWS:
            row = ab.get(label)
            if row is None:
                bad.append(f"About: row {label!r} missing")
                continue
            cells = row[1:] if rel else row            # the release column comes first
            if rel:
                cmp("About", f"{label} (release)", k, row[0], rel[k])
            for s, got in zip(("drugs", "toxins", "total"), cells):
                cmp("About", f"{label} (live {s})", k, got, live[s][k])

    # Data page
    data = _read(docs_dir / "data.md") or ""
    if rel:
        dt = nv.parse_table(data, nv.DATA_HEAD)
        if dt is None:
            bad.append("Data page: the research dataset's numbers table is missing")
        else:
            for k, label in rn.ROWS:
                cmp("Data page", label, k, (dt.get(label) or [None])[0], rel[k])
    elif release is None:
        bad.append("data/release-numbers.json is missing: no release column and no Data page table")

    # the Zenodo README of the research dataset
    if zenodo_readme is not None and rel:
        z = _read(Path(zenodo_readme)) or ""
        m = re.search(r"Counted records \(toxins are not included\): ([\d,]+) drugs have at least one "
                      r"record that was not rejected, ([\d,]+) popPK, ([\d,]+) PD and ([\d,]+) PGx "
                      r"records, from ([\d,]+) papers", z)
        if not m:
            bad.append("Zenodo README: the counted-records sentence is missing")
        else:
            got = [int(x.replace(",", "")) for x in m.groups()]
            for name, g, w in zip(("drugs", "popPK", "PD", "PGx", "papers"), got,
                                  (rel["drugs"], rel["pk"], rel["pd"], rel["pgx"], rel["papers"])):
                cmp("Zenodo README", name, None, g, w)

    if same_snapshot and rel:
        for k, label in rn.ROWS:
            if live["drugs"][k] != rel[k]:
                bad.append(f"same snapshot: {label}: live drugs {live['drugs'][k]}, release {rel[k]}")
    return bad


def main(argv=None) -> int:
    import argparse
    from pharmacolib import paths
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docs-dir", type=Path, default=None)
    ap.add_argument("--zenodo-readme", type=Path, default=None)
    ap.add_argument("--same-snapshot", action="store_true")
    ap.add_argument("--kb", action="store_true",
                    help="also list drugs and toxins that hold records but have no page")
    a = ap.parse_args(argv)
    docs = a.docs_dir or paths.docs_dir()
    bad = check(docs, a.zenodo_readme, a.same_snapshot, a.kb)
    for b in bad:
        print(f"[check-numbers] {b}")
    print(f"[check-numbers] {'OK' if not bad else str(len(bad)) + ' disagreement(s)'}")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
