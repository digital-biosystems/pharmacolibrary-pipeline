#!/usr/bin/env python3
"""
rag/chunk.py — turn the knowledge base into retrievable chunks.

WHAT GETS INDEXED, AND WHY EACH KIND EXISTS

The published SQLite already answers structured questions: which drugs have a PD model, what
is Q49 for tolvaptan. What it cannot answer is anything whose evidence is prose or a picture
— why two papers disagree, which absorption structure a model used, why a paper was never
extracted. Those live in the full text, the tables and the figures, so those are what this
indexes:

    fulltext  TEI <div> sections           model structure, covariate choices, assay methods
    caption   TEI <figure> heads/figDesc   the highest-precision pointer to a table or plot
    table     *_table_*.md                 where the parameter estimates actually are
    chart     *_chart_data.json            digitized plots: axes, type, series summary
    record    _interpretv2 entries         the bridge from prose back to an extracted record
    verdict   _screenv2/_reviewv2/_validatev2   why a paper was screened out or flagged
    abstract  {stem}_abstract.txt          fallback for papers with no full text

Each chunk carries (drug_slug, stem), so any hit joins to the KB export and can be answered
with the numbers from there rather than with numbers read out of the retrieved text.

TWO TRAPS THIS AVOIDS

Symlinks. drugs_view_* are relative symlinks back into drugs/, so a recursive glob sees the
same paper two or three times — 10,622 TEI files present as 34,273. Every input path is
resolved and deduplicated by realpath before it is read; without that the index silently
triples and retrieval returns the same chunk repeatedly.

Charts that are not charts. Only about 46% of *_chart_data.json describe an actual chart;
the rest are the extractor's record that a figure held no plottable data. Indexing them all
fills the store with near-identical empty scaffolds, so `is_chart` gates them.

DETERMINISM. Same discipline as export/sqlite.py: inputs sorted, page size pinned, VACUUM,
and the result byte-compared before it replaces anything. Chunk ids are therefore a function
of the KB alone — which matters because the vector file addresses chunks by row number, and
a reshuffled id space would silently point every embedding at the wrong text.

    python -m pharmacolib.rag.chunk --source ddd --stats
    python -m pharmacolib.rag.chunk --source ddd --out data/rag/chunks.sqlite
"""
from __future__ import annotations

import argparse
import json
import re
import sqlite3
import tempfile
from pathlib import Path

import yaml
from lxml import etree

from pharmacolib import paths

TEI_NS = {"t": "http://www.tei-c.org/ns/1.0"}

# ~700 tokens at the usual 4 chars/token, with 15% overlap so a parameter sentence that
# straddles a boundary survives in one piece somewhere.
CHUNK_CHARS = 2800
OVERLAP_CHARS = 420
MIN_CHARS = 120          # below this a chunk is a heading or a stray fragment, not evidence

SCHEMA = """
CREATE TABLE chunk (
  id         INTEGER PRIMARY KEY,   -- == row index in vectors.npy; never reuse or reorder
  kind       TEXT NOT NULL,
  drug_slug  TEXT NOT NULL,
  stem       TEXT NOT NULL,
  section    TEXT,
  ord        INTEGER NOT NULL,
  text       TEXT NOT NULL,
  asset_path TEXT,                  -- PNG/JSON on disk, so a hit can show the figure
  record_id  TEXT,                  -- interpret uid; joins to the KB export by (stem, scenario)
  n_char     INTEGER NOT NULL
);
CREATE INDEX chunk_drug ON chunk(drug_slug, kind);
CREATE INDEX chunk_stem ON chunk(stem);

-- Lexical recall alongside the vectors. An embedding generalises, which is exactly wrong for
-- a token like CYP2C19*2, NONMEM or Q27: the nearest neighbours of an allele are other
-- alleles. FTS5 rowid == chunk.id, so a lexical hit and a vector hit name the same row and
-- can be fused without a join.
CREATE VIRTUAL TABLE chunk_fts USING fts5(text, tokenize='porter unicode61');
"""


def _yaml(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        return yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


def _ws(text: str) -> str:
    return re.sub(r"\s+", " ", text or "").strip()


def _split(text: str) -> list[str]:
    """Windows of CHUNK_CHARS with OVERLAP_CHARS of run-up, cut at a sentence end."""
    text = _ws(text)
    if len(text) <= CHUNK_CHARS:
        return [text] if len(text) >= MIN_CHARS else []
    out, start = [], 0
    while start < len(text):
        end = min(start + CHUNK_CHARS, len(text))
        if end < len(text):
            # Prefer a sentence boundary in the last fifth of the window.
            dot = text.rfind(". ", start + CHUNK_CHARS * 4 // 5, end)
            if dot > 0:
                end = dot + 1
        piece = text[start:end].strip()
        if len(piece) >= MIN_CHARS:
            out.append(piece)
        if end >= len(text):
            break
        start = max(end - OVERLAP_CHARS, start + 1)
    return out


def _stem_of(path: Path, marker: str) -> str:
    """`Lanke_2019_extracted.tei.xml` -> `Lanke_2019`, `Shoaf_2017_table_4.md` -> `Shoaf_2017`."""
    name = path.name
    cut = name.find(marker)
    return name[:cut] if cut > 0 else path.stem


# ── the seven chunk kinds ──────────────────────────────────────────────────────────────

def _tei_chunks(tei: Path, slug: str) -> list[dict]:
    """Sections and figure captions. Never chunk across a section boundary."""
    try:
        root = etree.parse(str(tei)).getroot()
    except Exception:
        return []
    stem = _stem_of(tei, "_extracted.tei")
    out = []
    body = root.find(".//t:text/t:body", TEI_NS)
    if body is not None:
        for div in body.findall(".//t:div", TEI_NS):
            head = div.find("t:head", TEI_NS)
            section = _ws(head.text if head is not None else "") or None
            text = _ws(" ".join(div.itertext()))
            for piece in _split(text):
                out.append(dict(kind="fulltext", drug_slug=slug, stem=stem,
                                section=section, text=piece))
    # Captions are their own chunks: a table caption is the most precise thing in the paper
    # for "which table holds the parameter estimates", and it is three lines long.
    for fig in root.findall(".//t:figure", TEI_NS):
        head = fig.find("t:head", TEI_NS)
        desc = fig.find("t:figDesc", TEI_NS)
        text = _ws(" ".join(x for x in (
            head.text if head is not None else "",
            _ws(" ".join(desc.itertext())) if desc is not None else "") if x))
        if len(text) >= 40:
            out.append(dict(kind="caption", drug_slug=slug, stem=stem,
                            section=fig.get("type") or "figure", text=text))
    return out


def _table_chunks(md: Path, slug: str) -> list[dict]:
    """One chunk per table, never split — half a table is worse than no table."""
    text = md.read_text(encoding="utf-8", errors="replace").strip()
    if len(text) < MIN_CHARS:
        return []
    return [dict(kind="table", drug_slug=slug, stem=_stem_of(md, "_table_"),
                 section=md.name[md.name.find("_table_") + 1:].removesuffix(".md"),
                 text=text[:8000], asset_path=str(md))]


def _chart_chunks(js: Path, slug: str) -> list[dict]:
    """A text proxy for the plot: what it shows, on which axes, over what range.

    The image is not embedded — scientific plots retrieve badly as pixels and well as their
    axis titles. asset_path carries the PNG so an answer can still show it.
    """
    try:
        d = json.loads(js.read_text(encoding="utf-8"))
    except Exception:
        return []
    if not isinstance(d, dict) or not d.get("is_chart"):
        return []
    # A dual-axis plot stores a LIST of axes, a single-axis plot a bare dict. Both occur.
    def axis(v) -> str:
        items = v if isinstance(v, list) else [v]
        out = []
        for a in items:
            if not isinstance(a, dict) or not a.get("title"):
                continue
            out.append(f"{a['title']}{' ' + a['unit'] if a.get('unit') else ''}")
        return " and ".join(out)

    xa, ya = axis(d.get("x_axis") or {}), axis(d.get("y_axis") or {})
    series = d.get("series") or []
    npts = d.get("number_data_points")
    parts = [
        f"Chart: {d.get('chart_type') or 'unspecified type'}.",
        f"Title: {d.get('title')}." if d.get("title") else "",
        f"X axis: {xa}." if xa else "",
        f"Y axis: {ya}." if ya else "",
        f"{len(series)} series." if series else "",
        f"{npts} digitized data points." if npts else "",
        f"Notes: {d.get('notes')}" if d.get("notes") else "",
    ]
    text = _ws(" ".join(p for p in parts if p))
    if len(text) < 40:
        return []
    img = d.get("source_image")
    asset = str(js.parent / img) if img else str(js)
    return [dict(kind="chart", drug_slug=slug, stem=_stem_of(js, "_figure_"),
                 section=d.get("chart_type"), text=text, asset_path=asset)]


def _record_chunks(pdir: Path, slug: str) -> list[dict]:
    """One card per extracted popPK record — the bridge from prose back to a record."""
    out = []
    for uid, rec in sorted((_yaml(pdir / "_interpretv2.yaml") or {}).items()):
        if not isinstance(rec, dict):
            continue
        stem = str(uid).split("::")[0]
        params = rec.get("parameters") or []
        if isinstance(params, dict):
            params = list(params.values())
        shown = []
        for p in params[:25]:
            if not isinstance(p, dict):
                continue
            name = p.get("name") or p.get("parameter_name") or p.get("parameter_id")
            shown.append(f"{name} = {p.get('value')} {p.get('unit_verbatim') or ''}".strip())
        # The uid suffix IS the record's identity — a paper reporting nine parameters stores
        # them as Hannam_2018::cl_ibu_l_h_70_kg_1, ::v_ibu_l_70_kg_1 and so on, all sharing a
        # stem, a population and a parameterization. Dropping it rendered seven of the nine
        # to byte-identical cards that differed only in the record they pointed at.
        label = str(uid).split("::", 1)[1].replace("_", " ") if "::" in str(uid) else None
        parts = [
            f"Extracted popPK record from {stem}"
            + (f", reporting {label}." if label else "."),
            f"Scenario: {rec.get('scenario')}." if rec.get("scenario") else "",
            f"Population: {rec.get('population')}." if rec.get("population") else "",
            f"Measured compound: {rec.get('measured_compound')}."
            if rec.get("measured_compound") else "",
            f"Parameterization: {rec.get('parameterization')}."
            if rec.get("parameterization") else "",
            ("Parameters: " + "; ".join(shown) + ".") if shown else "",
        ]
        text = _ws(" ".join(p for p in parts if p))
        if len(text) >= 60:
            out.append(dict(kind="record", drug_slug=slug, stem=stem,
                            section="popPK", text=text, record_id=str(uid)))
    return out


def _verdict_chunks(pdir: Path, slug: str) -> list[dict]:
    """Why a paper was screened out, flagged or reviewed — the curation queue, as prose."""
    out = []
    screen = _yaml(pdir / "_screenv2.yaml")
    for stem, v in sorted(screen.items()):
        if not isinstance(v, dict):
            continue
        parts = [
            f"Screening verdict for {stem}.",
            f"Population: {v.get('population')}." if v.get("population") else "",
            f"Condition: {v.get('condition')}." if v.get("condition") else "",
            f"Subjects: {v.get('n_subjects')}." if v.get("n_subjects") else "",
            f"Population PK study: {v.get('is_poppk')}." if v.get("is_poppk") else "",
            f"Software: {v.get('software')}." if v.get("software") else "",
            f"Primary analyte: {v.get('primary_analyte')}." if v.get("primary_analyte") else "",
            f"Table hint: {v.get('final_table_hint')}." if v.get("final_table_hint") else "",
        ]
        text = _ws(" ".join(p for p in parts if p))
        if len(text) >= 60:
            out.append(dict(kind="verdict", drug_slug=slug, stem=stem,
                            section="screen", text=text))
    # The relevance files are the ONLY place the pipeline writes down why a paper was turned
    # away — the screen file describes papers it accepted. Without these, "why was this paper
    # not extracted" retrieves papers' own Data Extraction methods sections instead, which is
    # exactly what it did before they were indexed.
    for fname, domain in (("_pk_relevance.yaml", "popPK"), ("_pd_relevance.yaml", "PD"),
                          ("_pgx_relevance.yaml", "PGx")):
        for stem, v in sorted((_yaml(pdir / fname) or {}).items()):
            if not isinstance(v, dict):
                continue
            reason = _ws(str(v.get("reason") or ""))
            if len(reason) < 40:
                continue
            text = _ws(
                f"Relevance verdict for {stem} ({domain}): {v.get('verdict') or 'unscored'}, "
                f"judged {'relevant' if v.get('relevant') else 'not relevant'} for extraction. "
                f"Relevance {v.get('relevance')}/10, extractability {v.get('extractability')}/10. "
                f"Reason: {reason}")
            out.append(dict(kind="verdict", drug_slug=slug, stem=stem,
                            section=f"relevance/{domain}", text=text[:4000]))
    # Reviewer guidance is already written for a human, so it is indexed verbatim.
    for fname, label in (("_reviewv2.yaml", "review"), ("_validatev2.yaml", "validate")):
        for stem, v in sorted((_yaml(pdir / fname) or {}).items()):
            if not isinstance(v, dict):
                continue
            blob = v.get("reviewer_guidance") or v.get("guidance") or v.get("summary")
            if isinstance(blob, dict):
                blob = " ".join(str(x) for x in blob.values())
            text = _ws(f"{label.capitalize()} note for {stem}. {blob}" if blob else "")
            if len(text) >= 80:
                out.append(dict(kind="verdict", drug_slug=slug, stem=stem,
                                section=label, text=text[:4000]))
    return out


def _abstract_chunks(pdir: Path, slug: str, has_fulltext: set[str]) -> list[dict]:
    """Only for papers with no TEI — otherwise this duplicates the full text's opening."""
    out = []
    for txt in sorted(pdir.glob("*_abstract.txt")):
        stem = _stem_of(txt, "_abstract.txt")
        if stem in has_fulltext:
            continue
        body = _ws(txt.read_text(encoding="utf-8", errors="replace"))
        for piece in _split(body):
            out.append(dict(kind="abstract", drug_slug=slug, stem=stem,
                            section="abstract", text=piece))
    return out


# ── assembly ───────────────────────────────────────────────────────────────────────────

def chunks_for_drug(drug_dir: Path) -> list[dict]:
    slug = drug_dir.name
    out: list[dict] = []
    edir, pdir = drug_dir / "extracted", drug_dir / "papers"

    tei_files, fulltext_stems = [], set()
    if edir.is_dir():
        for f in sorted(edir.glob("*.tei.xml")):
            tei_files.append(f)
            fulltext_stems.add(_stem_of(f, "_extracted.tei"))
    for f in tei_files:
        out += _tei_chunks(f, slug)
    if edir.is_dir():
        for f in sorted(edir.glob("*_table_*.md")):
            out += _table_chunks(f, slug)
        for f in sorted(edir.glob("*_chart_data.json")):
            out += _chart_chunks(f, slug)
    if pdir.is_dir():
        out += _record_chunks(pdir, slug)
        out += _verdict_chunks(pdir, slug)
        out += _abstract_chunks(pdir, slug, fulltext_stems)
    return out


def build(out_path: Path, *, source: str = "ddd", include_toxins: bool = False) -> dict:
    dirs = list(paths.resolve_source_dirs(source))
    if include_toxins:
        dirs += list(paths.iter_toxin_dirs())
    # realpath, then dedup: the view roots are symlinks into drugs/, and a drug reached
    # through two views would otherwise be chunked twice under two different slugs.
    seen, real = set(), []
    for d in dirs:
        if d is None:
            continue
        r = d.resolve()
        if r not in seen and r.is_dir():
            seen.add(r)
            real.append(r)
    real.sort(key=lambda p: p.name)

    tmp = Path(tempfile.mkdtemp()) / "chunks.sqlite"
    conn = sqlite3.connect(tmp)
    conn.execute("PRAGMA page_size = 4096")
    conn.executescript(SCHEMA)

    st = {"drugs": 0, "chunks": 0, "kinds": {}, "chars": 0, "deduped": 0}
    cid = 0
    for d in real:
        rows = chunks_for_drug(d)
        if not rows:
            continue
        st["drugs"] += 1
        # ord is per (stem, kind) so a chunk's position within its paper is recoverable.
        counters: dict[tuple, int] = {}
        # A caption repeated in the TEI, or a boilerplate "Data Availability Statement", would
        # otherwise occupy two rows with identical text and identical provenance — two
        # embeddings of the same sentence, competing for the same top-k slot. Duplicates
        # ACROSS drugs are kept: one paper legitimately files under two drugs, and the drug is
        # what a reader filters on.
        emitted: set[tuple] = set()
        for r in rows:
            fingerprint = (r["kind"], r["stem"], r["text"])
            if fingerprint in emitted:
                st["deduped"] = st.get("deduped", 0) + 1
                continue
            emitted.add(fingerprint)
            key = (r["stem"], r["kind"])
            counters[key] = counters.get(key, 0) + 1
            text = r["text"]
            conn.execute(
                "INSERT INTO chunk VALUES (?,?,?,?,?,?,?,?,?,?)",
                (cid, r["kind"], r["drug_slug"], r["stem"], r.get("section"),
                 counters[key], text, r.get("asset_path"), r.get("record_id"), len(text)))
            conn.execute("INSERT INTO chunk_fts(rowid, text) VALUES (?,?)", (cid, text))
            cid += 1
            st["chunks"] += 1
            st["chars"] += len(text)
            st["kinds"][r["kind"]] = st["kinds"].get(r["kind"], 0) + 1

    conn.commit()
    conn.execute("VACUUM")
    conn.close()

    data = tmp.read_bytes()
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
    ap.add_argument("--out", default="data/rag/chunks.sqlite")
    ap.add_argument("--source", default="ddd")
    ap.add_argument("--toxins", action="store_true", help="include the toxin store")
    ap.add_argument("--dry-run", action="store_true", help="build into a temp file; write nothing")
    ap.add_argument("--stats", action="store_true", help="per-kind breakdown and size estimate")
    args = ap.parse_args()

    out = Path(tempfile.mkdtemp()) / "dry.sqlite" if args.dry_run else Path(args.out)
    st = build(out, source=args.source, include_toxins=args.toxins)

    print(f"[chunk] source={args.source} drugs={st['drugs']} chunks={st['chunks']} "
          f"deduped={st.get('deduped', 0)} "
          f"{st['bytes'] / 1e6:.1f} MB -> {out}"
          + ("" if args.dry_run else ("  (changed)" if st["changed"] else "  (unchanged)")))
    if args.stats and st["chunks"]:
        print(f"[chunk] {'kind':10s} {'count':>7} {'share':>7} {'mean chars':>11}")
        by_kind_chars: dict[str, int] = {}
        conn = sqlite3.connect(out)
        for kind, n, mean in conn.execute(
                "SELECT kind, count(*), avg(n_char) FROM chunk GROUP BY kind ORDER BY 2 DESC"):
            by_kind_chars[kind] = n
            print(f"[chunk] {kind:10s} {n:7d} {100 * n / st['chunks']:6.1f}% {mean:11.0f}")
        conn.close()
        # 1024-dim float32 is what the embedder produces; this is the file Phase 2 writes.
        print(f"[chunk] vectors at 1024-dim float32 would be "
              f"{st['chunks'] * 1024 * 4 / 2**20:.0f} MiB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
