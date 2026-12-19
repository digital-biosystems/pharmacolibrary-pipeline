"""docs/public_check.py — prove a site folder holds nothing the public build may not publish.

The public build (pharmacolib.publish_profile) leaves out what comes from DrugBank's full
database and the abstracts whose licence does not allow republishing them. This check reads
the written site, not the code that wrote it, so a path the gating missed shows up here:

  data/adme-<hash>.sqlite       no adme_actor row with evidence 'drugbank_actor', no adme_text row
  data/knowledge-<hash>.sqlite  no passage of kind 'drugbank'; every abstract's licence in
                                publish_profile.ABSTRACT_LICENCES
  generated pages (*.md)        none of MARKERS, the phrases that only DrugBank-derived content
                                writes

    python -m pharmacolib.docs.public_check [--docs-dir DIR]     # exit 1 when anything is found

build_set runs it after the site-wide pages of a public build.
"""
from __future__ import annotations

import argparse
import json
import os
import sqlite3
import tempfile
from pathlib import Path

from pharmacolib import publish_profile as pp

# Phrases only DrugBank-derived content puts on a page (docs.build, drug_about,
# pk.report_extraction). The 'groups' line is DrugBank's status groups.
MARKERS = (
    "| DrugBank actor |",
    "| DrugBank ADME |",
    "named in DrugBank's ADME text",
    "Tissue mappings from DrugBank molecular actors",
    "DrugBank's routes and dosage forms",
    "- **groups:**",
    "withdrawn (DrugBank)",
    "db:withdrawn",
    '<span class="chip mut">investigational</span>',
    '<span class="chip mut">illicit</span>',
    '<a href="https://creativecommons.org/licenses/by-nc/4.0/">CC BY-NC 4.0</a></small></p>',
    '<a href="https://go.drugbank.com/releases/latest">DrugBank licence</a>, not for redistribution',
)
# Generated content only: the authored pages (LICENSE, notices, CONTRIBUTING) name DrugBank to
# say what is left out.
PAGE_DIRS = ("drugs", "toxins", "atc", "ledger", "review", "issues", "nlmixr2lib")
PAGE_FILES = ("README.md", "ledger.md", "review.md", "_sidebar.md", "issues.md", "pipeline.md")


def _sqlite(docs: Path, pointer: str) -> Path | None:
    """The database data/<pointer> names, reassembled from its parts when it is split."""
    f = docs / "data" / pointer
    if not f.is_file():
        return None
    meta = json.loads(f.read_text(encoding="utf-8"))
    parts = meta.get("parts")
    if not parts:
        p = docs / "data" / meta["file"]
        return p if p.is_file() else None
    tmp = Path(tempfile.mkdtemp()) / meta["file"]
    with open(tmp, "wb") as out:
        for part in parts:
            out.write((docs / "data" / part).read_bytes())
    return tmp


def check_databases(docs: Path) -> list[str]:
    problems = []
    adme = _sqlite(docs, "adme-latest.json")
    if adme:
        c = sqlite3.connect(f"file:{adme}?mode=ro", uri=True)
        n = c.execute("SELECT count(*) FROM adme_actor WHERE evidence = 'drugbank_actor'").fetchone()[0]
        if n:
            problems.append(f"{adme.name}: {n} adme_actor row(s) with evidence 'drugbank_actor'")
        n = c.execute("SELECT count(*) FROM adme_text").fetchone()[0]
        if n:
            problems.append(f"{adme.name}: {n} adme_text row(s) (DrugBank ADME text)")
        c.close()
    demo = docs / "data" / "demo-sites.json"
    if demo.is_file() and "drugbank_actor" in demo.read_text(encoding="utf-8"):
        problems.append("demo-sites.json: DrugBank actor rows (the home page anatomogram)")
    know = _sqlite(docs, "knowledge-latest.json")
    if know:
        c = sqlite3.connect(f"file:{know}?mode=ro", uri=True)
        n = c.execute("SELECT count(*) FROM passage WHERE kind = 'drugbank'").fetchone()[0]
        if n:
            problems.append(f"{know.name}: {n} DrugBank passage(s)")
        bad = [(lic, n) for lic, n in c.execute(
            "SELECT coalesce(license, ''), count(*) FROM passage WHERE kind = 'abstract' GROUP BY 1")
            if not pp.abstract_allowed(lic)]
        if bad:
            problems.append(f"{know.name}: abstracts under licences not allowed in public: "
                            + ", ".join(f"{lic or 'none'} ({n})" for lic, n in bad))
        c.close()
    return problems


def _pages(docs: Path):
    for name in PAGE_FILES:
        f = docs / name
        if f.is_file():
            yield f
    for sub in PAGE_DIRS:
        root = docs / sub
        if not root.is_dir():
            continue
        for dirpath, _, files in os.walk(root):
            for fn in files:
                if fn.endswith(".md"):
                    yield Path(dirpath) / fn


def check_pages(docs: Path, *, limit: int = 20) -> list[str]:
    hits: dict[str, list[str]] = {}
    for f in _pages(docs):
        try:
            text = f.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        for m in MARKERS:
            if m in text:
                hits.setdefault(m, []).append(str(f.relative_to(docs)))
    return [f"{len(files)} page(s) contain {m!r}, e.g. {', '.join(files[:3])}"
            for m, files in list(hits.items())[:limit]]


def check(docs: Path) -> list[str]:
    return check_databases(docs) + check_pages(docs)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docs-dir", type=Path, help="site folder (default: the public site)")
    args = ap.parse_args()
    if args.docs_dir:
        docs = args.docs_dir
    else:
        pp.set_profile(pp.PUBLIC)
        from pharmacolib import paths
        docs = paths.docs_dir()
    problems = check(docs)
    for p in problems:
        print(f"[public-check] {p}")
    print(f"[public-check] {docs}: " + ("OK" if not problems else f"{len(problems)} problem(s)"))
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
