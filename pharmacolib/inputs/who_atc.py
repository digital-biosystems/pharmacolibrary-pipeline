"""Download the WHO ATC/DDD Index (https://atcddd.fhi.no/atc_ddd_index/) as one CSV table.

The index is browsed one code at a time: the page of a code links every code above it, the
code itself and, on its own lines, the codes one level below. The page of a level-4 code
(A01AA) holds instead a table of its substances (level 5, A01AA01) with their defined daily
doses: one row per route, where the code and name are given only on the first row.

    python -m pharmacolib.inputs.who_atc [--output-dir DIR] [--root A ...] [--delay S]

writes "WHO ATC-DDD <date>.csv" with the columns atc_code, atc_name, ddd, uom, adm_r, note:
one row per code of levels 1-4 (no DDD columns), then one row per substance and route, in
the order of the index (each code followed by the codes below it). The data belong to the
WHO Collaborating Centre for Drug Statistics Methodology and are used under its terms,
https://atcddd.fhi.no/copyright_disclaimer/ ; they are not part of this repository.
"""
from __future__ import annotations

import argparse
import csv
import re
import time
from datetime import date
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import requests
from bs4 import BeautifulSoup

from pharmacolib.tls import verify

INDEX_URL = "https://atcddd.fhi.no/atc_ddd_index/"
ROOTS = ("A", "B", "C", "D", "G", "H", "J", "L", "M", "N", "P", "R", "S", "V")
COLUMNS = ("atc_code", "atc_name", "ddd", "uom", "adm_r", "note")
# the length of a code at each level: A, A01, A01A, A01AA, A01AA01
LEVEL_LENGTHS = (1, 3, 4, 5, 7)
_CODE = re.compile(r"^[A-Z](\d\d([A-Z]([A-Z](\d\d)?)?)?)?$")


def _clean(text: str) -> str:
    return " ".join(text.replace("\xa0", " ").split())


def _code_of(href: str) -> str:
    return (parse_qs(urlparse(href).query).get("code") or [""])[0]


def code_names(html: str) -> dict[str, str]:
    """{code: name} of every index link on a page, in page order."""
    content = BeautifulSoup(html, "html.parser").find(id="content")
    out: dict[str, str] = {}
    for a in content.find_all("a", href=True) if content else ():
        if a.parent.name != "b":                # "Show text from Guidelines" links the code too
            continue
        code = _code_of(a["href"])
        if _CODE.match(code) and len(code) < 7:
            out.setdefault(code, _clean(a.get_text()))
    return out


def children(html: str, code: str) -> list[tuple[str, str]]:
    """The codes one level below *code* that its page lists, with their names."""
    depth = LEVEL_LENGTHS.index(len(code))
    want = LEVEL_LENGTHS[depth + 1]
    return [(c, n) for c, n in code_names(html).items() if len(c) == want and c.startswith(code)]


def substances(html: str) -> list[list[str]]:
    """The rows of a level-4 page's substance table: [code, name, ddd, unit, route, note]."""
    content = BeautifulSoup(html, "html.parser").find(id="content")
    table = content.find("table") if content else None
    rows, code, name = [], "", ""
    for tr in table.find_all("tr") if table else ():
        cells = [_clean(td.get_text()) for td in tr.find_all("td")]
        if len(cells) < 6 or cells[0] == "ATC code":
            continue
        code, name = cells[0] or code, cells[1] or name
        rows.append([code, name, *cells[2:6]])
    return rows


class Index:
    """The index pages, fetched one at a time with a pause between requests."""

    def __init__(self, *, delay: float = 0.5, timeout: float = 60, session=None):
        self.delay, self.timeout = delay, timeout
        self.session = session or requests.Session()

    def page(self, code: str) -> str:
        time.sleep(self.delay)
        r = self.session.get(INDEX_URL, params={"code": code, "showdescription": "no"},
                             timeout=self.timeout, verify=verify())
        r.raise_for_status()
        return r.text


def rows(index: Index, roots=ROOTS):
    """The table's rows, depth first. A page that cannot be read stops the download: a partial
    table would pass for a complete one."""
    def walk(code: str):
        html = index.page(code)
        if len(code) == LEVEL_LENGTHS[3]:
            yield from substances(html)
            return
        for child, name in children(html, code):
            yield [child, name, "", "", "", ""]
            yield from walk(child)

    for root in roots:
        print(f"[who_atc] {root}", flush=True)
        html = index.page(root)
        yield [root, code_names(html).get(root, ""), "", "", "", ""]
        for child, name in children(html, root):
            yield [child, name, "", "", "", ""]
            yield from walk(child)


def download(output_dir: Path, *, roots=ROOTS, delay: float = 0.5, timeout: float = 60) -> Path:
    """Write the dated CSV into *output_dir* (through a temporary file) and return its path."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    out = output_dir / f"WHO ATC-DDD {date.today().isoformat()}.csv"
    tmp = out.with_suffix(".csv.part")
    index = Index(delay=delay, timeout=timeout)
    with tmp.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(COLUMNS)
        n = 0
        for row in rows(index, roots):
            w.writerow(row)
            n += 1
    tmp.replace(out)
    print(f"[who_atc] {n} rows -> {out}")
    return out


def main(argv=None) -> int:
    from pharmacolib import paths
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--output-dir", type=Path, default=paths.INPUTS / "atc_codes" / "output")
    ap.add_argument("--root", action="append", choices=ROOTS, help="only these anatomical groups")
    ap.add_argument("--delay", type=float, default=0.5, help="seconds between requests")
    ap.add_argument("--timeout", type=float, default=60, help="seconds per request")
    a = ap.parse_args(argv)
    download(a.output_dir, roots=a.root or ROOTS, delay=a.delay, timeout=a.timeout)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
