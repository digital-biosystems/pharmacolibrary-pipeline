"""The FDA's drug-interaction tables: which drugs are substrates, inhibitors or inducers of
which CYP enzyme or transporter.

Source: "Drug Development and Drug Interactions | Table of Substrates, Inhibitors and
Inducers" on fda.gov (FDA_URL below), a work of the U.S. Government and so in the public
domain. It replaces DrugBank's curated actor lists as the public build's source of
drug-to-enzyme and drug-to-transporter roles (adme_sites).

The page carries numbered tables, read here by their heading:

  1-1  in vitro marker reactions           skipped: reactions, not drugs
  1-2  in vitro selective inhibitors       inhibitor,  in vitro
  1-3  in vitro inducers                   inducer,    in vitro
  2-1  clinical index substrates           substrate,  clinical
  2-2  clinical index inhibitors           inhibitor,  clinical (strong / moderate)
  2-3  clinical index inducers             inducer,    clinical (strong / moderate)
  3-1  in vitro transporter substrates     substrate,  in vitro
  3-2  in vitro transporter inhibitors     inhibitor,  in vitro

The enzyme tables name the enzyme (CYP1A2); the transporter tables name the transporter and
its gene (P-gp, ABCB1), so the gene column is used when present. A cell holds the drugs as a
comma-separated list with footnote markers, "-" when there are none.

    python -m pharmacolib.inputs.fda_ddi [--out DIR]     # writes fda-ddi-<date>.json

There is no versioned endpoint: the page is HTML that FDA edits in place. parse() therefore
checks each table's heading and header row and raises when they no longer match, rather than
writing a table it has misread. Snapshots are kept, so an earlier one stays readable.
"""
from __future__ import annotations

import argparse
import json
import re
from datetime import date, timezone, datetime
from pathlib import Path

import requests
from bs4 import BeautifulSoup

from pharmacolib import paths, tls

FDA_URL = ("https://www.fda.gov/drugs/drug-interactions-labeling/"
           "drug-development-and-drug-interactions-table-substrates-inhibitors-and-inducers")

# heading number -> (role, setting, the header cells the table must have)
TABLES = {
    "1-2": ("inhibitor", "in vitro", ("enzyme", "inhibitor")),
    "1-3": ("inducer", "in vitro", ("enzyme", "inducer")),
    "2-1": ("substrate", "clinical", ("enzyme", "substrates")),
    "2-2": ("inhibitor", "clinical", ("enzyme", "inhibitors")),
    "2-3": ("inducer", "clinical", ("", "inducers")),
    "3-1": ("substrate", "in vitro", ("transporter", "gene", "substrate")),
    "3-2": ("inhibitor", "in vitro", ("transporter", "gene", "inhibitor")),
}
SKIP = {"1-1"}                                   # marker reactions: not drugs
_HEADING = re.compile(r"^Table\s+(\d-\d)\b")
_FOOTNOTES = re.compile(r"^[a-z](\s*,\s*[a-z])*$")     # "(a)", "(a,b,c,d)"
_STRENGTH = re.compile(r"\b(strong|moderate|weak)\b", re.I)


def _text(el) -> str:
    return " ".join(el.get_text(" ", strip=True).replace("\xa0", " ").split())


def split_names(cell: str) -> list[str]:
    """The drug names in one table cell, without footnote markers. A name followed by another
    name in brackets ("elacridar (GF120918)") keeps both; "-" and "" give nothing."""
    out: list[str] = []
    for part in re.split(r"[;,](?![^(]*\))", cell):
        part = part.strip()
        if not part or part in {"-", "–", "—", "none", "N/A"}:
            continue
        extra = []
        def take(m):
            inner = m.group(1).strip()
            if not _FOOTNOTES.match(inner):
                extra.append(inner)
            return " "
        name = " ".join(re.sub(r"\(([^()]*)\)", take, part).split())
        for n in (name, *extra):
            n = n.strip(" .*†‡")
            if len(n) > 2 and n.lower() not in {n2.lower() for n2 in out}:
                out.append(n)
    return out


def _rows_of(table, number: str, role: str, setting: str) -> list[dict]:
    trs = table.find_all("tr")
    header = [_text(td).lower() for td in trs[0].find_all(["td", "th"])]
    want = TABLES[number][2]
    if len(header) < len(want) or not all(w in h for w, h in zip(want, header)):
        raise ValueError(f"FDA table {number}: unexpected header {header}, expected {want}")
    has_gene = "gene" in header[1] if len(header) > 1 else False
    rows = []
    for tr in trs[1:]:
        cells = [_text(td) for td in tr.find_all(["td", "th"])]
        if len(cells) < 2:
            continue
        actor = re.sub(r"\s*\([^)]*\)\s*$", "", cells[0]).strip()
        gene = cells[1].strip() if has_gene else ""
        if not actor:
            continue
        for i, cell in enumerate(cells[2 if has_gene else 1:], start=2 if has_gene else 1):
            strength = _STRENGTH.search(header[i]).group(1).lower() if i < len(header) and _STRENGTH.search(header[i]) else None
            for name in split_names(cell):
                rows.append({"drug": name, "actor": actor, "gene": gene or actor, "role": role,
                             "setting": setting, "strength": strength, "table": number,
                             "kind": "transporter" if has_gene else "enzyme"})
    return rows


def parse(html: str) -> list[dict]:
    """Every (drug, actor, gene, role) row of the page's tables, in page order."""
    soup = BeautifulSoup(html, "html.parser")
    rows: list[dict] = []
    seen: set[str] = set()
    for table in soup.find_all("table"):
        heading = table.find_previous(string=_HEADING)
        number = _HEADING.match(str(heading).strip()).group(1) if heading else None
        if number is None or number in SKIP or number in seen:
            continue
        seen.add(number)
        if number in TABLES:
            role, setting, _ = TABLES[number]
            rows += _rows_of(table, number, role, setting)
    missing = set(TABLES) - seen
    if missing:
        raise ValueError(f"FDA page: tables {sorted(missing)} not found — the page layout changed")
    return rows


def download(out_dir: Path | None = None, *, timeout: float = 60) -> Path:
    """Fetch the page, parse it and write fda-ddi-<date>.json into the raw inputs."""
    out_dir = Path(out_dir) if out_dir else paths.raw_inputs_root() / "fda_ddi"
    out_dir.mkdir(parents=True, exist_ok=True)
    r = requests.get(FDA_URL, timeout=timeout, verify=tls.verify(),
                     headers={"User-Agent": "pharmacolibrary-pipeline"})
    r.raise_for_status()
    rows = parse(r.text)
    out = out_dir / f"fda-ddi-{date.today().isoformat()}.json"
    payload = {"source": "FDA, Drug Development and Drug Interactions: Table of Substrates, "
                         "Inhibitors and Inducers",
               "url": FDA_URL,
               "licence": "public domain (work of the U.S. Government)",
               "retrieved": datetime.now(timezone.utc).isoformat(timespec="seconds"),
               "rows": rows}
    out.write_text(json.dumps(payload, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[fda_ddi] {len(rows)} rows, {len({r['drug'].lower() for r in rows})} drug names -> {out}")
    return out


def latest(out_dir: Path | None = None) -> dict:
    """The newest snapshot's payload, or {} when none was downloaded."""
    out_dir = Path(out_dir) if out_dir else paths.raw_inputs_root() / "fda_ddi"
    files = sorted(out_dir.glob("fda-ddi-*.json")) if out_dir.is_dir() else []
    if not files:
        return {}
    try:
        return json.loads(files[-1].read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=None, help="output folder (default: raw inputs)")
    ap.add_argument("--timeout", type=float, default=60)
    a = ap.parse_args(argv)
    download(a.out, timeout=a.timeout)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
