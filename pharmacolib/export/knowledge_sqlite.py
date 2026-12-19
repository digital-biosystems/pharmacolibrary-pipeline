#!/usr/bin/env python3
"""
export/knowledge_sqlite.py — the free text behind the query database, for retrieval.

WHY A SECOND FILE

The query database (export/sqlite.py) holds what was extracted: records, parameters, papers.
A small in-browser model asked "how is metformin eliminated" or "what does CPIC say about
clopidogrel and CYP2C19" has nothing to read there, so it answers from memory — and a 0.8B
model's memory is where invented numbers come from. This file holds the prose that answers
those questions, cut into passages a search can rank, so the Query chat can put the few
relevant ones into the prompt (retrieval-augmented generation) and the model reads instead
of recalls.

It is a separate file because it is only useful with a language model on: a reader who never
enables one never downloads it.

WHAT IS IN IT (only for the drugs the query database holds)

    drugbank   description, indication, mechanism, pharmacodynamics, absorption, metabolism,
               half-life, volume of distribution, clearance, protein binding
               (sources/drugbank.yaml; DrugBank's licence, not redistributable — attributed per
               passage; local build only)
    guideline  CPIC / DPWG / ... guideline annotations (ClinPGx, CC BY-SA 4.0)
    clinical   ClinPGx clinical annotations, evidence level 1A-2B, with the per-genotype text
    abstract   the abstract of every paper an extracted record came from (PubMed)

The public build (pharmacolib.publish_profile) leaves out the drugbank passages and every
abstract whose licence does not allow it to be republished; the local build keeps them.

Each passage carries its drug, source, URL and licence, so the page can cite what the model
was shown. `passage_fts` is an FTS4 index (porter stemming) over title and text: the site's
sql.js build has FTS3/4 but not FTS5, so ranking (BM25) is computed in the page from
matchinfo().

DETERMINISM. As export/sqlite.py: inputs sorted, page size pinned, the index optimised and
the file VACUUMed, then byte-compared before it replaces anything.

    python -m pharmacolib.export.knowledge_sqlite --db data/rag/kb.sqlite --out build/knowledge.sqlite
"""
from __future__ import annotations

import argparse
import csv
import html
import json
import re
import sqlite3
import tempfile
from pathlib import Path

import yaml

from pharmacolib import paths

# the `license` of a DrugBank passage: the full database is under DrugBank's own licence
# (https://go.drugbank.com/releases/latest), which does not allow redistribution; only the local
# build holds these passages
DRUGBANK_LICENSE = "DrugBank licence (no redistribution)"

SCHEMA = """
CREATE TABLE passage (
  id        INTEGER PRIMARY KEY,
  drug_slug TEXT NOT NULL,       -- drug.slug in the query database
  kind      TEXT NOT NULL,       -- drugbank | guideline | clinical | abstract
  field     TEXT,                -- drugbank field, guideline source (CPIC, DPWG), paper stem
  gene      TEXT,                -- gene symbol(s) for guideline / clinical passages
  title     TEXT NOT NULL,
  text      TEXT NOT NULL,
  source    TEXT NOT NULL,       -- short citation: 'DrugBank DB00331', 'PMID 36977628'
  url       TEXT,
  license   TEXT
);
CREATE INDEX passage_drug ON passage(drug_slug);
CREATE VIRTUAL TABLE passage_fts USING fts4(content="passage", title, text, tokenize=porter);
"""

DRUGBANK_FIELDS = [
    ("description", "description"),
    ("indication", "indication"),
    ("mechanism_of_action", "mechanism of action"),
    ("pharmacodynamics", "pharmacodynamics"),
    ("absorption", "absorption"),
    ("metabolism", "metabolism"),
    ("half_life", "half-life"),
    ("volume_of_distribution", "volume of distribution"),
    ("clearance", "clearance"),
    ("protein_binding", "protein binding"),
]
CLINICAL_LEVELS = {"1A", "1B", "2A", "2B"}
# about 150-250 tokens: four or five fit a small model's budget next to the rows
MAX_CHARS = 900

CLINPGX = paths.RAW_INPUTS / "clinpgx"


def _clean(s) -> str:
    """Prose without DrugBank's reference keys ([L12207,A176173]), Markdown emphasis or
    stray carriage returns."""
    s = str(s or "")
    s = re.sub(r"\[(?:[A-Z]{1,2}\d+(?:,\s*)?)+\]", "", s)
    s = re.sub(r"\[([^\[\]]{1,80})\]", r"\1", s)        # DrugBank's drug links: [aspirin]
    s = s.replace("\r", "").replace("**", "")
    s = re.sub(r"[ \t]+", " ", s)
    s = re.sub(r"\n\s*\n+", "\n", s)
    return s.strip()


def _strip_html(s: str) -> str:
    s = re.sub(r"<(br|/p|/h\d|/li|/tr)\s*/?>", "\n", s or "", flags=re.I)
    s = re.sub(r"</t[dh]>", " | ", s, flags=re.I)
    s = re.sub(r"<[^>]+>", " ", s)
    return _clean(html.unescape(s))


def _chunks(text: str, limit: int = MAX_CHARS) -> list[str]:
    """Split at sentence ends into pieces of at most ~limit characters; a sentence longer
    than the limit stays whole rather than being cut mid-claim."""
    text = re.sub(r"\s+", " ", text).strip()
    if len(text) <= limit:
        return [text] if text else []
    out, cur = [], ""
    for sent in re.split(r"(?<=[.!?])\s+(?=[A-Z(\[])", text):
        if cur and len(cur) + 1 + len(sent) > limit:
            out.append(cur)
            cur = sent
        else:
            cur = f"{cur} {sent}".strip()
    if cur:
        out.append(cur)
    # a 'sentence' far over the limit is a table flattened to text: cut it at words
    res = []
    for c in out:
        while len(c) > 2 * limit:
            cut = c.rfind(" ", 0, limit) if " " in c[:limit] else limit
            res.append(c[:cut])
            c = c[cut:].strip()
        res.append(c)
    return res


def _yaml(path: Path) -> dict:
    try:
        return yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def _drugbank_xml(path: Path) -> dict:
    """The drug's own fields from sources/drugbank.xml, in full. drugbank.yaml cut several
    fields at 200 characters (metformin's clearance ends 'approximately 9', the XML says
    '90% … within the first 24 hours'), so the XML wins wherever it is present. Only the
    top-level elements are read: <description> also occurs inside nested records."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError):
        return {}
    out = {}
    for el in root:
        tag = el.tag.rsplit("}", 1)[-1].replace("-", "_")
        if tag == "drugbank_id" and el.get("primary") == "true":
            out["drugbank_id"] = (el.text or "").strip()
        elif tag in dict(DRUGBANK_FIELDS) and (el.text or "").strip():
            out[tag] = el.text
    return out


def _drug_dirs() -> dict[str, Path]:
    out = {}
    for d in list(paths.iter_drug_dirs()) + list(paths.iter_toxin_dirs()):
        out.setdefault(d.name, d)
    return out


def _clinpgx_names(kb: sqlite3.Connection) -> dict[str, set[str]]:
    """lower-cased name → slugs: generic names and synonyms (not brands) from the query database."""
    names: dict[str, set[str]] = {}
    for slug, name in kb.execute("SELECT slug, generic_name FROM drug"):
        names.setdefault(str(name).lower(), set()).add(slug)
    for alias, slug in kb.execute("SELECT alias, slug FROM drug_alias WHERE kind = 'synonym'"):
        names.setdefault(alias, set()).add(slug)
    return names


def _guidelines(names: dict[str, set[str]]):
    d = CLINPGX / "guidelineAnnotations"
    if not d.is_dir():
        return
    for f in sorted(d.glob("PA*.json")):
        try:
            g = json.loads(f.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        g = g.get("guideline", g)
        slugs = sorted({s for c in g.get("relatedChemicals") or []
                        for s in names.get(str(c.get("name", "")).lower(), ())})
        if not slugs:
            continue
        genes = ",".join(sorted({x.get("symbol") for x in g.get("relatedGenes") or [] if x.get("symbol")}))
        summary = _strip_html((g.get("summaryMarkdown") or {}).get("html", ""))
        body = _strip_html((g.get("textMarkdown") or {}).get("html", ""))
        text = summary + ("\n" + body if body else "")
        gid = g.get("id")
        for slug in slugs:
            yield (slug, "guideline", g.get("source"), genes, g.get("name") or f.stem, text,
                   f"ClinPGx {gid}", f"https://www.clinpgx.org/guidelineAnnotation/{gid}", "CC BY-SA 4.0")


def _clinical(names: dict[str, set[str]]):
    d = CLINPGX / "clinicalAnnotations"
    ann, alleles = d / "clinical_annotations.tsv", d / "clinical_ann_alleles.tsv"
    if not ann.is_file():
        return
    texts: dict[str, list[str]] = {}
    if alleles.is_file():
        with alleles.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                t = (r.get("Annotation Text") or "").strip()
                if t:
                    texts.setdefault(r["Clinical Annotation ID"], []).append(
                        f"{r.get('Genotype/Allele') or ''}: {t}".strip(": "))
    with ann.open(encoding="utf-8") as fh:
        rows = sorted(csv.DictReader(fh, delimiter="\t"), key=lambda r: r["Clinical Annotation ID"])
    for r in rows:
        if (r.get("Level of Evidence") or "").strip() not in CLINICAL_LEVELS:
            continue
        drugs = [x.strip().lower() for x in (r.get("Drug(s)") or "").split(";")]
        slugs = sorted({s for x in drugs for s in names.get(x, ())})
        if not slugs:
            continue
        aid, gene = r["Clinical Annotation ID"], (r.get("Gene") or "").strip()
        title = (f"{gene} {r.get('Variant/Haplotypes') or ''} — {r.get('Phenotype Category') or ''}"
                 f" (ClinPGx clinical annotation, level {r['Level of Evidence']})").strip()
        head = (f"Drugs: {r.get('Drug(s)')}. Phenotypes: {r.get('Phenotype(s)') or '—'}. "
                f"Evidence level {r['Level of Evidence']}.")
        text = head + " " + " ".join(texts.get(aid, []))
        for slug in slugs:
            yield (slug, "clinical", r.get("Phenotype Category"), gene, title, text,
                   f"ClinPGx {aid}", r.get("URL") or f"https://www.clinpgx.org/clinicalAnnotation/{aid}",
                   "CC BY-SA 4.0")


def build(out_path: Path, kb_db: Path) -> dict:
    """Write the passage database for the drugs in the query database `kb_db`."""
    kb = sqlite3.connect(f"file:{kb_db}?mode=ro", uri=True)
    tmp = Path(tempfile.mkdtemp()) / "knowledge.sqlite"
    conn = sqlite3.connect(tmp)
    conn.execute("PRAGMA page_size = 4096")
    conn.executescript(SCHEMA)
    dirs = _drug_dirs()
    st = {"drugbank": 0, "guideline": 0, "clinical": 0, "abstract": 0}
    rows: list[tuple] = []

    from pharmacolib import publish_profile as pp
    # The public build carries no DrugBank prose, and only abstracts whose licence allows
    # them to be republished (publish_profile); the local build carries everything.
    with_drugbank = pp.drugbank_allowed()
    st["abstract_withheld"] = 0
    drugs = kb.execute("SELECT slug, generic_name FROM drug ORDER BY slug").fetchall()
    for slug, name in drugs:
        if not with_drugbank:
            break
        d = dirs.get(slug)
        db = _yaml(d / "sources" / "drugbank.yaml") if d else {}
        if d and (d / "sources" / "drugbank.xml").is_file():
            db = {**db, **_drugbank_xml(d / "sources" / "drugbank.xml")}
        dbid = db.get("drugbank_id")
        for key, label in DRUGBANK_FIELDS:
            text = _clean(db.get(key))
            if len(text) < 20:
                continue
            for i, chunk in enumerate(_chunks(text)):
                rows.append((slug, "drugbank", key, None, f"{name} — {label}", chunk,
                             f"DrugBank {dbid}" if dbid else "DrugBank",
                             f"https://go.drugbank.com/drugs/{dbid}" if dbid else None, DRUGBANK_LICENSE))

    names = _clinpgx_names(kb)
    for row in list(_guidelines(names)) + list(_clinical(names)):
        for chunk in _chunks(row[5]):
            rows.append(row[:5] + (chunk,) + row[6:])

    papers = kb.execute("SELECT stem, drug_slug, title, year, doi, pmid, journal, license "
                        "FROM paper ORDER BY drug_slug, stem").fetchall()
    for stem, slug, title, year, doi, pmid, journal, lic in papers:
        d = dirs.get(slug)
        meta = _yaml(d / "papers" / f"{stem}_metadata.yaml") if d else {}
        abstract = _clean(meta.get("abstract"))
        if len(abstract) < 80:
            continue
        if not pp.abstract_allowed(lic):
            st["abstract_withheld"] += 1
            continue
        cite = f"{stem.replace('_', ' ')}" + (f", PMID {pmid}" if pmid else "")
        url = (f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid
               else f"https://doi.org/{doi}" if doi else None)
        for chunk in _chunks(abstract):
            rows.append((slug, "abstract", stem, None, str(title or stem).strip(), chunk, cite, url,
                         lic or "unknown"))
    kb.close()

    rows.sort(key=lambda r: (r[0], ["drugbank", "guideline", "clinical", "abstract"].index(r[1])))
    for i, r in enumerate(rows, 1):
        conn.execute("INSERT INTO passage VALUES (?,?,?,?,?,?,?,?,?,?)", (i,) + tuple(r))
        st[r[1]] += 1
    conn.execute("INSERT INTO passage_fts(docid, title, text) SELECT id, title, text FROM passage ORDER BY id")
    conn.execute("INSERT INTO passage_fts(passage_fts) VALUES ('optimize')")
    conn.commit()
    conn.execute("VACUUM")
    conn.close()

    data = tmp.read_bytes()
    st["passages"] = len(rows)
    st["drugs"] = len({r[0] for r in rows})
    st["bytes"] = len(data)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    st["changed"] = not (out_path.is_file() and out_path.read_bytes() == data)
    if st["changed"]:
        out_path.write_bytes(data)
    return st


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True, help="the query database (export.sqlite) whose drugs to cover")
    ap.add_argument("--out", default="build/knowledge.sqlite")
    ap.add_argument("--dry-run", action="store_true", help="build into a temp file; write nothing")
    args = ap.parse_args()
    out = Path(tempfile.mkdtemp()) / "dry.sqlite" if args.dry_run else Path(args.out)
    st = build(out, Path(args.db))
    print(f"[knowledge] drugs={st['drugs']} passages={st['passages']} drugbank={st['drugbank']} "
          f"guideline={st['guideline']} clinical={st['clinical']} abstract={st['abstract']}")
    print(f"[knowledge] {st['bytes'] / 1e6:.1f} MB -> {out}"
          + ("" if args.dry_run else ("  (changed)" if st["changed"] else "  (unchanged)")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
