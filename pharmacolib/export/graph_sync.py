#!/usr/bin/env python3
"""
export/graph_sync.py — one drug's knowledge as a Neo4j subgraph, kept in step with its files.

WHO WRITES THE GRAPH, AND WHEN

    scholar    never. Its stage files (screen, locate, transcribe, interpret, validate,
               cross-checks) are provisional until validate has run; the sync reads them.
    engineer   pk.engineer_agent.engineer_agent_create() calls sync_drug_safe() last, on both
               of its exits — also when nothing was buildable, because a drug whose records
               were all rejected still has papers, checks and reasons the graph answers with.
               The engineer turns extracted records into representations (Modelica, SBML,
               CellML, MATLAB, bundles, docs pages) and the graph is one more, written the way
               the docs pages are: the engineer asks, this module is the only writer.
    reviewer   never — it never mutates another agent's artifact. Its verdicts
               (_reviewv2.yaml) reach the graph because pk.orchestrate and
               pk.reviewer_agent_set call sync_drug_safe() again after it.
    by hand    `--source dbs` syncs every drug of a set whose files changed since its last sync
               (a scholar-only run, a curated paper, a sync skipped because Neo4j was down).

ONE NORMALISATION. Records, parameters and their statuses come from export.sqlite.drug_rows(),
the dicts the SQLite export inserts; text chunks from rag.chunk.chunks_for_drug(); table cells
and column roles from pk.table_semantics. The graph adds what a table holds badly: evidence
links down to the table cell or passage, check results, cross-checks, screening decisions,
compounds, models and simulations.

EVIDENCE. A parameter gets one SUPPORTED_BY edge per locator it cites.
    table cell  -> (:Table)  locator rowR:colC, the cell text, its column header, the column's
                             role from pk.table_semantics (estimate, alternative = bootstrap,
                             interval, uncertainty, random_effect …) and value_match: whether
                             that cell holds the stored number. A parameter citing five cells
                             of a row (base, final, bootstrap mean, 5th, 95th percentile) gets
                             five edges, so the cell its value came from, and that cell's
                             role, is visible. Once one cited cell holds the number, the other
                             cells cited in that row are context, not evidence: method
                             cited_row_context, value_match null (a transcript cites a whole
                             row of an NCA table, so Cmax would otherwise be "contradicted" by
                             the AUC and t1/2 cells beside it). An empty cell matches nothing
                             and contradicts nothing: value_match null, empty_cell true.
    prose       -> (:Chunk)  results_prose / methods_prose / other_prose / abstract / review /
                             a PD quote: the quote, else the number, is searched in that paper's
                             passages, matching section type first. Found: an edge to the
                             passage. Not found: an edge to the (:Paper), verified = false.
`verified` is a textual check — the number and the parameter's label (or the quote) are
printed there — not a judgement that the value is right.

PER-DRUG REPLACE. A sync deletes what the drug owns — its records with their parameters,
evidence and check edges, its models, simulations, claims and compounds, and its own edges to
shared nodes — and writes it again in ONE transaction, so a reader never sees half a drug.
Shared nodes are merged and never deleted by a drug sync: Paper (DOI, else PMID, else
drug/stem — a paper filed under two drugs is one node), Chunk, Table and Figure (owned by their
paper), Guideline and ClinicalAnnotation (ClinPGx, linked to every drug they name), Reference,
Gene, QCode, AtcCode, Category, Check, DataSource. A paper's stale chunks, tables and figures
are removed only when no other drug studies it; an annotation's stale passages when its text
changed; a paper's references when its reference list is read again. `--gc` removes papers,
annotations, DrugBank passages and references nothing links to. No statement here deletes
outside the drug being synced and the nodes it reads itself.

SKIP WHEN UNCHANGED. The Drug node keeps a hash of every input file's (path, size, mtime) and
LOADER_VERSION; a sync with the same hash does nothing (`--force` overrides). Bump
LOADER_VERSION whenever this module's output changes.

NO MODEL CALLS. The engineer is deterministic (O4) and so is this. Chunk vectors are written
only by `--embed`, a separate step: --backend einfracz (e-INFRA CZ, qwen3-embedding-4b, 2560-d;
key as for the scholar), ollama (a host's /api/embed, default jina-embeddings-v5-omni-small) or
openai. A chunk keeps its vector across syncs because its key contains the hash of its text;
the vector index is rebuilt when a model of another dimension is used. `--search` embeds a
question with the same model (qwen3-embedding's query instruction added) and returns the
nearest passages with their paper or source, drugs and the parameters they support.

LICENCES. Paper Chunk, Table and Figure nodes carry the paper's licence and `open_text` (a CC
licence or public domain). Unknown counts as closed: publish only open_text, and send closed
text to an outside service only where that service already receives it (--embed --open-only
sends open text alone). DrugBank passages are under DrugBank's licence (no redistribution),
ClinPGx ones CC BY-SA 4.0.

OTHER TEXT. DrugBank's prose fields, cut into passages as export.knowledge_sqlite cuts them
(an about-sentence based on a DrugBank field CITES_TEXT that field's passages). ClinPGx
guideline annotations and level 1A-2B clinical annotations naming the drug, read from
paths.RAW_INPUTS/clinpgx (guidelineAnnotations/PA*.json, clinicalAnnotations/*.tsv; set
PHARMACOLIB_INPUTS_ROOT) — absent there, the drug simply has none. Figures are the images
extract.figures cut from the PDF, numbered in extraction order (not the printed figure
number), with what chart digitisation read; a chart passage points at its figure, a table's
caption passage at its table. A paper's GROBID reference list becomes Reference nodes, and
CITES wherever a reference is a paper in the graph (DOI, PMID, or a title within a year).

GRAPH (keys in braces)

    (:Drug {slug})              ids, structure, brands, groups, EU status, graph_input_hash
    (:Paper {key})              title, year, doi, pmid, journal, authors, license, oa_status
    (:Chunk {key})              kind, section, section_type, text, license, open_text, embedding
                                (kind drugbank / guideline / clinical: also title, source, url)
    (:Table {key})              table_id, ids (TEI id + extracted ids), label, caption, text
    (:Figure {key})             number (extraction order), image, chart_type, title, axes
    (:Guideline {id}) (:ClinicalAnnotation {id})   ClinPGx: source, recommendation, level …
    (:Reference {id})           doi, pmid, title, title_norm, year, journal
    (:Record:PK|PD|PGx {key})   status/route (validate), review verdict, cross-check, truth
                                comparison, population, dosing; PD family/driver; PGx gene
    (:Parameter {key})          value, value_si, unit_si, compound, link_method, IIV
    (:Compound {key}) (:QCode {parameter_id}) (:Gene {symbol}) (:Check {id})
    (:Model {model_id}) (:Simulation {model_id}) (:Claim {key}) (:DataSource {name})
    (:AtcCode {code}) (:Category {name})

    (Drug)-[:STUDIED_IN {stem}]->(Paper)        (Paper)-[:SCREENED {domain, …}]->(Drug)
    (Chunk|Table|Figure)-[:IN_PAPER]->(Paper)   (Chunk)-[:OF_TABLE]->(Table)
    (Chunk)-[:OF_FIGURE]->(Figure)              (Chunk)-[:ABOUT]->(Drug)
    (Chunk)-[:FROM_SOURCE]->(DataSource)        (Claim)-[:CITES_TEXT {field}]->(Chunk)
    (Guideline|ClinicalAnnotation)-[:FOR_DRUG]->(Drug), -[:FOR_GENE]->(Gene)
    (Chunk)-[:IN_GUIDELINE]->(Guideline)        (Chunk)-[:IN_ANNOTATION]->(ClinicalAnnotation)
    (Paper)-[:REFERENCES]->(Reference)          (Paper)-[:CITES {by}]->(Paper)
    (Record)-[:OF_DRUG]->(Drug)                 (Record)-[:FROM_PAPER]->(Paper)
    (Record)-[:HAS_PARAMETER]->(Parameter)      (Parameter)-[:IS_A]->(QCode)
    (Parameter)-[:SUPPORTED_BY {kind, locator, verified, …}]->(Table|Chunk|Paper)
    (Parameter)-[:REPORTED_IN {borrowed}]->(Paper)
    (Drug)-[:HAS_COMPOUND]->(Compound)          (Parameter)-[:OF_COMPOUND]->(Compound)
    (Record)-[:MEASURES]->(Compound)            (Record)-[:CHECKED {stage, status, …}]->(Check)
    (Record:PD)-[:DRIVEN_BY {kind}]->(Record:PK), or -[:DRIVEN_BY_PAPER {kind}]->(Paper)
    (Record:PGx)-[:FOR_GENE]->(Gene)            (Record:PGx)-[:MODIFIES]->(QCode)
    (Record)-[:EMITTED_AS]->(Model)-[:SIMULATED_AS]->(Simulation)
    (Drug)-[:CLASSIFIED_AS]->(AtcCode)-[:PART_OF]->(AtcCode)
    (Drug)-[:IN_CATEGORY {source}]->(Category)
    (Drug)-[:DESCRIBED_BY]->(Claim)-[:BASED_ON {field}]->(DataSource)

export/neo4j.py loads the whole corpus from kb.sqlite with the same labels but row-number
keys for Record and Parameter; load the two into different databases.

CONFIGURATION — off until a graph is configured, so tests and hosts without one are unaffected:
    PK_GRAPH_URI (e.g. bolt://localhost:7688), or "graph": {"uri": …} in
    pharmacolibrary.local.json; PK_GRAPH_USER (neo4j), PK_GRAPH_DATABASE (neo4j); the password
    in PK_GRAPH_PASSWORD or the private file ~/.config/pharmacolibrary/neo4j_password (mode 600,
    outside git; PK_GRAPH_PASSWORD_FILE overrides). PK_GRAPH_SYNC=0 turns the agents' hooks off.

    python -m pharmacolib.export.graph_sync --drug tolvaptan            # sync one drug
    python -m pharmacolib.export.graph_sync --drug tolvaptan --dry-run  # counts, no DB
    python -m pharmacolib.export.graph_sync --source dbs                # changed drugs
    python -m pharmacolib.export.graph_sync --source dbs --check        # stale or not
    python -m pharmacolib.export.graph_sync --embed --backend einfracz [--drug X]
    python -m pharmacolib.export.graph_sync --embed --host http://…:11434 [--open-only]
    python -m pharmacolib.export.graph_sync --embed --backend einfracz --source ddd \
        --scope evidence             # abstract, results, tables, passages parameters cite
    python -m pharmacolib.export.graph_sync --search "tolvaptan clearance and eGFR" \
        --backend einfracz [--drug tolvaptan] [--k 10]
    python -m pharmacolib.export.graph_sync --gc
"""
from __future__ import annotations

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import csv
import hashlib
import json
import os
import re
import time
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

import yaml
from lxml import etree

from pharmacolib import paths
from pharmacolib.export import knowledge_sqlite as ksql
from pharmacolib.export import sqlite as sqlite_export
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk import table_semantics as ts
from pharmacolib.rag import chunk as rag_chunk

LOADER_VERSION = 5   # 5: cited_row_context, empty cited cells value_match null
PASSWORD_FILE = Path("~/.config/pharmacolibrary/neo4j_password")
XML_ID = "{http://www.w3.org/XML/1998/namespace}id"
# rag.chunk kinds that are the paper's own text; its record/verdict cards are graph nodes here
TEXT_KINDS = ("fulltext", "caption", "table", "chart", "abstract")
OPEN_LICENSE = re.compile(r"^(?:cc|public[ _-]?domain$|pd$)", re.I)
CELL_RE = re.compile(r"(?P<tid>.+):(?P<part>row|header)(?P<row>\d+):col(?P<col>\d+)")
# where a prose locator points, as rag.chunk section types to search first
PROSE_SECTIONS = {"results_prose": ("results",), "methods_prose": ("methods",),
                  "discussion_prose": ("discussion",), "abstract": ("abstract",),
                  "other_prose": (), "review": ()}
# the column roles that hold a point estimate (pk.table_semantics._column_role)
ESTIMATE_ROLES = ("estimate", "value", "random_effect")
# heading keywords → section type; GROBID headings are noisy ('| INTRODUC TI ON',
# 'Accepted Article', 'DMD # 83907'), so they are compared with every non-letter removed
_SECTION_TYPES = (("abstract", "abstract"), ("introduc", "introduction"),
                  ("background", "introduction"), ("method", "methods"),
                  ("material", "methods"), ("patient", "methods"), ("subject", "methods"),
                  ("studydesign", "methods"), ("analys", "methods"), ("assay", "methods"),
                  ("modeling", "methods"), ("modelling", "methods"),
                  ("result", "results"), ("discussion", "discussion"),
                  ("conclusion", "conclusion"), ("acknowledg", "backmatter"),
                  ("funding", "backmatter"), ("conflict", "backmatter"),
                  ("disclosure", "backmatter"), ("authorcontrib", "backmatter"),
                  ("reference", "backmatter"), ("supplement", "supplement"))
# a heading that names a whole section, not a subsection of one (compared as section_type does)
MAJOR_HEADING = re.compile(r"introduction|background|methods?|(?:materials?|patients?|subjects?)"
                           r"andmethods?|methodsandmaterials?|results?|resultsanddiscussion|"
                           r"discussion|conclusions?|acknowledge?ments?|references|funding|"
                           r"supplementar(?:y|ymaterials?|ydata)")
SCREEN_FILES = (("_pk_relevance.yaml", "pk"), ("_pd_relevance.yaml", "pd"),
                ("_pgx_relevance.yaml", "pgx"), ("_species.yaml", "species"),
                ("_screenv2.yaml", "pk_screen"), ("_screenpd.yaml", "pd_screen"),
                ("_screenpgx.yaml", "pgx_screen"))
# inputs whose (path, size, mtime) decide whether a drug is stale
HASHED = ("manifest.yaml", "sources", "papers", "extracted", "models", "sim")
DRUGBANK_LICENSE = ksql.DRUGBANK_LICENSE
CLINPGX_LICENSE = "CC BY-SA 4.0"
TEI = "{http://www.tei-c.org/ns/1.0}"
FIGURE_RE = re.compile(r"_figure_(\d+)\.png$")


# ── small helpers ─────────────────────────────────────────────────────────────

def _yaml(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except Exception:
        return {}
    return data if isinstance(data, dict) else {}


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8", "replace")).hexdigest()[:16]


def _prim(v):
    """A Neo4j property value: primitives as they are, lists of primitives, the rest as JSON."""
    if v is None or isinstance(v, (bool, int, float, str)):
        return v
    if isinstance(v, (list, tuple)):
        items = [x for x in v if x is not None]
        if all(isinstance(x, str) for x in items) or all(
                isinstance(x, (int, float)) and not isinstance(x, bool) for x in items):
            return list(items)
        return [x if isinstance(x, str) else json.dumps(x, default=str, ensure_ascii=False)
                for x in items]
    if isinstance(v, dict):
        return json.dumps(v, default=str, ensure_ascii=False, sort_keys=True) if v else None
    return str(v)


def _clean(props: dict) -> dict:
    """Properties without None (a `SET n += {k: null}` would delete k on a shared node)."""
    out = {}
    for k, v in props.items():
        v = _prim(v)
        if v is not None and v != []:
            out[k] = v
    return out


def _list(v) -> list:
    if v is None:
        return []
    if isinstance(v, str):
        return [v]
    return list(v) if isinstance(v, (list, tuple)) else [v]


def _doi(doi) -> str | None:
    d = re.sub(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", "", str(doi or "").strip(), flags=re.I)
    return d.lower() or None


def paper_key(slug: str, stem: str, meta: dict | None) -> str:
    """One Paper node per publication: the DOI, else the PMID, else the drug's own stem."""
    meta = meta or {}
    doi, pmid = _doi(meta.get("doi")), str(meta.get("pmid") or "").strip()
    return doi or (f"pmid:{pmid}" if pmid.isdigit() else f"{slug}/{stem}")


def section_type(kind: str, heading: str | None) -> str:
    if kind in ("table", "caption", "chart", "abstract"):
        return kind
    compact = re.sub(r"[^a-z]", "", (heading or "").lower())
    return next((t for needle, t in _SECTION_TYPES if needle in compact), "other")


def _tei_section_types(tei: Path) -> list[tuple[str | None, str]]:
    """(heading, section type) of each TEI <div>, in rag.chunk's order. A subsection's own
    heading rarely names its section ('Base Model', 'Covariate Model Building' under
    Results), and GROBID writes the major heading as an empty div of its own, which rag.chunk
    drops; so below a major heading every other heading takes the major's type."""
    try:
        body = etree.parse(str(tei)).getroot().find(f".//{TEI}text/{TEI}body")
    except Exception:
        return []
    if body is None:
        return []
    out, major = [], None
    for div in body.iter(f"{TEI}div"):
        head = div.find(f"{TEI}head")
        heading = rag_chunk._ws(head.text if head is not None else "") or None
        compact = re.sub(r"[^a-z]", "", (heading or "").lower())
        own = section_type("fulltext", heading)
        if MAJOR_HEADING.fullmatch(compact):
            major = own
        # back matter names itself (funding, conflicts), whatever section it follows
        out.append((heading, own if own in ("backmatter", "supplement") else major or own))
    return out


def _norm(text: str) -> str:
    """Text for matching: lower case, one space, one kind of dash and minus."""
    text = re.sub(r"[−–—‐‑]", "-", text or "").replace("·", ".").replace(" ", " ")
    return re.sub(r"\s+", " ", text).strip().lower()


def _value_re(value) -> re.Pattern | None:
    """The printed number, not a longer one that contains it: 5.36 matches '5.36 L/h' and
    '5,36', never '15.36' or '5.361'."""
    v = str(value or "").strip()
    if not re.fullmatch(r"[-+]?\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?", v):
        return None
    body = "[.,]".join(re.escape(part) for part in re.split(r"[.,]", v.lstrip("+")))
    return re.compile(rf"(?<![\d.,]){body}(?![\d]|[.,]\d)")


def _label_found(text_compact: str, names: list[str]) -> bool:
    for n in names:
        c = re.sub(r"[^a-z0-9]", "", re.sub(r"\([^)]*\)", "", str(n or "").lower()))
        if len(c) >= 2 and c in text_compact:
            return True
    return False


def _same_number(a, b) -> bool:
    x, y = _num(str(a).replace(",", ".") if a is not None else None), _num(b)
    return x is not None and y is not None and abs(x - y) <= 1e-9 * max(1.0, abs(x), abs(y))


def _rel(path) -> str | None:
    if not path:
        return None
    p = Path(path).resolve()
    for root in (paths.kb_root().resolve(), paths.kb_root()):
        try:
            return str(p.relative_to(root))
        except ValueError:
            continue
    return str(p)


@lru_cache(maxsize=1)
def _qcodes() -> dict:
    path = paths.INPUTS / "pk_ontology" / "pk_parameters.csv"
    out = {}
    if path.is_file():
        with path.open(encoding="utf-8-sig", newline="") as fh:
            for r in csv.DictReader(fh):
                pid = (r.get("parameter_id") or "").strip()
                if pid:
                    out[pid] = {"name": r.get("parameter_name"), "category": r.get("category_name"),
                                "units": r.get("units")}
    return out


@lru_cache(maxsize=1)
def _atc_names() -> dict:
    try:
        from pharmacolib.export.neo4j import ATC_CSV_DIR, load_atc
        return load_atc(ATC_CSV_DIR)
    except Exception:
        return {}


def _atc_chain(code: str) -> list[dict]:
    """The code and its ancestors (C03XA01 → C03XA → C03X → C03 → C)."""
    out, names = [], _atc_names()
    for n in (7, 5, 4, 3, 1):
        if len(code) < n or (n == 7 and len(code) != 7):
            continue
        c = code[:n]
        parent = {7: c[:5], 5: c[:4], 4: c[:3], 3: c[:1], 1: None}[n]
        out.append({"code": c, "parent": parent,
                    "props": _clean({"name": (names.get(c) or {}).get("name"),
                                     "level": {1: 1, 3: 2, 4: 3, 5: 4, 7: 5}[n]})})
    return out


# One Paper node is shared by every drug that files the paper, and each drug's copy of its
# metadata may differ: `literature.license --with-text` looks up only the copies with text, so a
# stub copy elsewhere has no licence. SET p += r.props let whichever drug synced LAST decide, and
# a stub's 'unknown' replaced the cc-by-nc of the copy whose full text the chunks carry (Ju_2025,
# Darwish_2026: the open export's verify found 2,790 such chunks and tables). A known licence
# (with its source and OA status) is therefore never replaced by an unknown one.
PAPER_MERGE = (
    "UNWIND $rows AS r MERGE (p:Paper {key: r.key}) "
    "WITH p, r, (p.license IS NOT NULL AND p.license <> 'unknown' "
    "            AND coalesce(r.props.license, 'unknown') = 'unknown') AS keep, "
    "     p.license AS lic, p.license_source AS lsrc, p.oa_status AS oa "
    "SET p += r.props "
    "SET p.license = CASE WHEN keep THEN lic ELSE p.license END, "
    "    p.license_source = CASE WHEN keep THEN lsrc ELSE p.license_source END, "
    "    p.oa_status = CASE WHEN keep THEN coalesce(oa, p.oa_status) ELSE p.oa_status END "
    "WITH p, r MATCH (d:Drug {slug: $slug}) CREATE (d)-[:STUDIED_IN {stem: r.stem}]->(p)")


# ── inputs ────────────────────────────────────────────────────────────────────

def input_hash(drug_dir: Path) -> str:
    """Identity of everything a sync reads: (relative path, size, mtime) of each file, plus
    LOADER_VERSION. Sizes and times, not contents — a drug's PDFs and TEI run to hundreds of
    MB, and a touched-but-unchanged file costs one redundant sync, never a stale graph."""
    h = hashlib.sha256(f"loader {LOADER_VERSION}\n{_clinpgx_stamp(str(_clinpgx_dir()))}\n".encode())
    for top in HASHED:
        p = drug_dir / top
        files = [p] if p.is_file() else sorted(x for x in p.rglob("*") if x.is_file()) \
            if p.is_dir() else []
        for f in files:
            st = f.stat()
            h.update(f"{f.relative_to(drug_dir)}\0{st.st_size}\0{st.st_mtime_ns}\n".encode())
    return h.hexdigest()[:16]


def _clinpgx_dir() -> Path:
    """ClinPGx downloads (pharmacolib.inputs.download --source clinpgx), shared by
    every drug: paths.RAW_INPUTS/clinpgx, as export.knowledge_sqlite reads them."""
    return Path(ksql.CLINPGX)


@lru_cache(maxsize=4)
def _clinpgx_stamp(root: str) -> str:
    """(name, size, mtime) of the ClinPGx files a sync reads — a new download makes every
    drug stale, once."""
    h = hashlib.sha256()
    for sub, pattern in (("guidelineAnnotations", "PA*.json"), ("clinicalAnnotations", "*.tsv")):
        d = Path(root) / sub
        for f in sorted(d.glob(pattern)) if d.is_dir() else []:
            st = f.stat()
            h.update(f"{sub}/{f.name}\0{st.st_size}\0{st.st_mtime_ns}\n".encode())
    return h.hexdigest()[:16]


@lru_cache(maxsize=4)
def _clinpgx_index(root: str) -> tuple[dict, dict]:
    """lower-cased drug name → ClinPGx guideline annotations, and → clinical annotations of
    evidence level 1A-2B (the levels export.knowledge_sqlite keeps). Read once per process."""
    guides: dict[str, list] = {}
    gdir = Path(root) / "guidelineAnnotations"
    for f in sorted(gdir.glob("PA*.json")) if gdir.is_dir() else []:
        try:
            g = json.loads(f.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        g = g.get("guideline", g) if isinstance(g, dict) else {}
        gid = g.get("id")
        if not gid:
            continue
        summary = ksql._strip_html((g.get("summaryMarkdown") or {}).get("html", ""))
        body = ksql._strip_html((g.get("textMarkdown") or {}).get("html", ""))
        row = {"id": gid, "text": summary + ("\n" + body if body else ""),
               "genes": sorted({x.get("symbol") for x in g.get("relatedGenes") or []
                                if isinstance(x, dict) and x.get("symbol")}),
               "props": _clean({
                   "id": gid, "source": g.get("source"), "name": g.get("name"),
                   "summary": summary[:4000] or None, "dosing_information": g.get("dosingInformation"),
                   "recommendation": g.get("recommendation"),
                   "alternate_drug": g.get("alternateDrugAvailable"), "pediatric": g.get("pediatric"),
                   "has_testing_info": g.get("hasTestingInfo"), "version": g.get("version"),
                   "url": f"https://www.clinpgx.org/guidelineAnnotation/{gid}",
                   "license": CLINPGX_LICENSE})}
        for c in g.get("relatedChemicals") or []:
            name = str((c or {}).get("name") or "").strip().lower()
            if name:
                guides.setdefault(name, []).append(row)
    clinical: dict[str, list] = {}
    cdir = Path(root) / "clinicalAnnotations"
    ann, alleles = cdir / "clinical_annotations.tsv", cdir / "clinical_ann_alleles.tsv"
    if ann.is_file():
        texts: dict[str, list[str]] = {}
        if alleles.is_file():
            with alleles.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    t = (r.get("Annotation Text") or "").strip()
                    if t:
                        texts.setdefault(r["Clinical Annotation ID"], []).append(
                            f"{r.get('Genotype/Allele') or ''}: {t}".strip(": "))
        with ann.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                level = (r.get("Level of Evidence") or "").strip()
                if level not in ksql.CLINICAL_LEVELS:
                    continue
                aid = r["Clinical Annotation ID"]
                genes = sorted({x.strip() for x in (r.get("Gene") or "").split(";") if x.strip()})
                head = (f"Drugs: {r.get('Drug(s)')}. Phenotypes: {r.get('Phenotype(s)') or '—'}. "
                        f"Evidence level {level}.")
                row = {"id": aid, "genes": genes,
                       "text": head + " " + " ".join(texts.get(aid, [])),
                       "props": _clean({
                           "id": aid, "level": level, "genes": genes,
                           "variants": r.get("Variant/Haplotypes"),
                           "phenotype_category": r.get("Phenotype Category"),
                           "phenotypes": r.get("Phenotype(s)"), "drugs": r.get("Drug(s)"),
                           "score": _num(r.get("Score")), "pmid_count": _num(r.get("PMID Count")),
                           "evidence_count": _num(r.get("Evidence Count")),
                           "specialty_population": r.get("Specialty Population") or None,
                           "updated": r.get("Latest History Date (YYYY-MM-DD)"),
                           "url": r.get("URL") or f"https://www.clinpgx.org/clinicalAnnotation/{aid}",
                           "license": CLINPGX_LICENSE})}
                for name in {x.strip().lower() for x in (r.get("Drug(s)") or "").split(";")}:
                    if name:
                        clinical.setdefault(name, []).append(row)
    return guides, clinical


def _title_norm(title) -> str | None:
    """A title for matching a reference to a paper: lower case, letters and digits only."""
    t = re.sub(r"[^a-z0-9]+", " ", str(title or "").lower()).strip()
    return t if len(t) >= 20 else None


def _references(tei: Path) -> list[dict]:
    """The reference list GROBID read from a paper, one row per entry that can be identified:
    id (the DOI, else pmid:N, else title:<normalised title>), doi, pmid, title, year, journal."""
    try:
        root = etree.parse(str(tei)).getroot()
    except Exception:
        return []
    text = lambda el: " ".join("".join(el.itertext()).split()) if el is not None else ""
    out = []
    for b in root.iterfind(f".//{TEI}listBibl/{TEI}biblStruct"):
        doi = _doi(text(b.find(f".//{TEI}idno[@type='DOI']"))) or None
        pmid = re.sub(r"\D", "", text(b.find(f".//{TEI}idno[@type='PMID']"))) or None
        title = text(b.find(f"{TEI}analytic/{TEI}title")) or text(b.find(f"{TEI}monogr/{TEI}title"))
        journal = text(b.find(f"{TEI}monogr/{TEI}title")) if b.find(f"{TEI}analytic") is not None \
            else ""
        date = b.find(f".//{TEI}imprint/{TEI}date")
        year = (date.get("when") or "")[:4] if date is not None else ""
        norm = _title_norm(title)
        ident = doi or (f"pmid:{pmid}" if pmid else f"title:{norm}" if norm else None)
        if ident:
            out.append(_clean({"id": ident, "doi": doi, "pmid": pmid, "title": title[:500] or None,
                               "title_norm": norm, "year": int(year) if year.isdigit() else None,
                               "journal": journal[:300] or None}))
    return out


def _captions(tei: Path) -> list[tuple[str | None, str | None, str]]:
    """(xml:id, figure type, caption text) of every TEI figure, the caption built exactly as
    rag.chunk builds its caption chunks, so a caption can be found by its chunk key."""
    try:
        root = etree.parse(str(tei)).getroot()
    except Exception:
        return []
    out = []
    for fig in root.findall(".//t:figure", rag_chunk.TEI_NS):
        head = fig.find("t:head", rag_chunk.TEI_NS)
        desc = fig.find("t:figDesc", rag_chunk.TEI_NS)
        text = rag_chunk._ws(" ".join(x for x in (
            head.text if head is not None else "",
            rag_chunk._ws(" ".join(desc.itertext())) if desc is not None else "") if x))
        if len(text) >= 40:
            out.append((fig.get(XML_ID), fig.get("type"), text))
    return out


def _figures(edir: Path, stem: str, pkey: str, lic: str) -> list[dict]:
    """One node per image extracted from the PDF ({stem}_figure_N.png, N in extraction order —
    not the printed figure number) with what chart digitisation read from it."""
    out = []
    for png in sorted(edir.glob(f"{stem}_figure_*.png")):
        m = FIGURE_RE.search(png.name)
        if not m or png.name != f"{stem}_figure_{m[1]}.png":
            continue
        n = int(m[1])
        chart = _yaml_json(edir / f"{stem}_figure_{n}_chart_data.json")

        def axis(v):
            items = v if isinstance(v, list) else [v]
            return " and ".join(f"{a['title']}{' (' + a['unit'] + ')' if a.get('unit') else ''}"
                                for a in items if isinstance(a, dict) and a.get("title")) or None
        is_chart = chart.get("is_chart")
        out.append({"key": f"{pkey}|figure_{n}", "paper": pkey, "image": png.name, "props": _clean({
            "key": f"{pkey}|figure_{n}", "stem": stem, "number": n, "image": _rel(png),
            "is_chart": is_chart if isinstance(is_chart, bool) else
            (str(is_chart).lower() == "true" if is_chart is not None else None),
            "chart_type": chart.get("chart_type"), "title": chart.get("title"),
            "x_axis": axis(chart.get("x_axis")), "y_axis": axis(chart.get("y_axis")),
            "n_series": len(chart.get("series") or []) or None,
            "n_points": _num(chart.get("number_data_points")),
            "notes": str(chart.get("notes"))[:1000] if chart.get("notes") else None,
            "digitized_by": chart.get("llm_model"), "license": lic,
            "open_text": bool(OPEN_LICENSE.match(lic))})})
    return out


def _tei_tables(tei: Path, stem: str) -> list[ts.Table]:
    """Every table of a TEI/JATS file, addressed by its xml:id (the scholar's locator ids)."""
    try:
        root = etree.parse(str(tei)).getroot()
    except Exception:
        return []
    local = lambda el: el.tag.rsplit("}", 1)[-1] if isinstance(el.tag, str) else ""
    out = []
    for box in root.iter():
        if local(box) not in ("figure", "table-wrap"):
            continue
        ident = box.get(XML_ID) or box.get("id")
        el = next((e for e in box.iter() if local(e) == "table"), None)
        if not ident or el is None:
            continue
        caption = " ".join(" ".join("".join(e.itertext()).split()) for e in box
                           if local(e) in ("head", "figDesc", "caption", "label"))
        note = " ".join(" ".join("".join(e.itertext()).split()) for e in box
                        if local(e) in ("note", "table-wrap-foot"))
        try:
            out.append(ts.from_xml(el, ident, caption, note, tei.name))
        except Exception:
            continue
    return out


def _extracted_tables(edir: Path, stem: str) -> list[tuple[ts.Table, list[str], str]]:
    """extract.tables / vision exports: (table, its ids, markdown text)."""
    out, seen = [], set()
    for f in sorted(edir.glob(f"{stem}_table_*.json")):
        try:
            data = json.loads(f.read_text(encoding="utf-8"))
            table = ts.from_export(data, f.stem, f.name)
        except Exception:
            continue
        ids = list(dict.fromkeys([f.stem, f"{stem}_table_{data.get('table_index', '?')}"]))
        out.append((table, ids, str(data.get("markdown") or "")))
        seen.add(f.stem)
    for f in sorted(edir.glob(f"{stem}_table_*.md")):
        if f.stem in seen:
            continue
        try:
            body = f.read_text(encoding="utf-8", errors="replace")
            out.append((ts.from_markdown(body, f.stem, f.name), [f.stem], body))
        except Exception:
            continue
    return out


def _grid_text(table: ts.Table, limit: int = 8000) -> str:
    lines = [table.caption] if table.caption else []
    lines += [" | ".join(c for c in row) for row in table.rows]
    if table.note:
        lines.append(table.note)
    return "\n".join(lines)[:limit]


class _Facts:
    """Cell facts per table (pk.table_semantics.facts with the scholar's label/cell readers)
    and its column headers, computed once per table and looked up by locator."""

    def __init__(self):
        self._by_table: dict[int, tuple[dict, list]] = {}

    def _load(self, table: ts.Table) -> tuple[dict, list]:
        k = id(table)
        if k not in self._by_table:
            try:
                fs = ts.facts(table, label_score=v2._table_label_score,
                              parse_cell=v2._parse_numeric_cell)
            except Exception:
                fs = []
            try:
                hs = ts.headers(table)
            except Exception:
                hs = []
            self._by_table[k] = ({f["source"]: f for f in fs}, hs)
        return self._by_table[k]

    def get(self, table: ts.Table) -> dict:
        return self._load(table)[0]

    def headers(self, table: ts.Table) -> list:
        return self._load(table)[1]

    @staticmethod
    def stacked_header(table: ts.Table, col: int) -> list[dict]:
        """The column's header as every row above the table's first numeric row prints it.

        ts.header_count() stops at the first row it cannot read as a header, so a header row
        it does not recognise is missing from ts.headers(); this path keeps every row above the
        data. It is for the evidence edge only; the scholar's reading is not changed."""
        first = next((i for i, row in enumerate(table.rows)
                      if any(ts.number(c) for c in row[1:])), len(table.rows))
        path = []
        for row in table.rows[:first]:
            text = row[col].strip() if col < len(row) else ""
            if text and (not path or path[-1]["text"] != text):
                path.append({"text": text})
        return path


# ── collect: one drug's graph rows, no database ───────────────────────────────

class _Paper:
    def __init__(self, g: dict, slug: str, pdir: Path, edir: Path):
        self.g, self.slug, self.pdir, self.edir = g, slug, pdir, edir
        self.keys: dict[str, str] = {}
        self._meta: dict[str, dict] = {}

    def meta(self, stem: str) -> dict:
        if stem not in self._meta:
            self._meta[stem] = _yaml(self.pdir / f"{stem}_metadata.yaml")
        return self._meta[stem]

    def __call__(self, stem: str) -> str:
        """The paper key of a stem filed under this drug — a node for it on first use."""
        if stem in self.keys:
            return self.keys[stem]
        meta = self.meta(stem)
        key = paper_key(self.slug, stem, meta)
        self.keys[stem] = key
        row = sqlite_export.paper_row(stem, meta) if meta else {"stem": stem}
        lic = meta.get("license")
        self.g["papers"].append({"key": key, "stem": stem, "props": _clean({
            "key": key, "stem": stem, "title": row.get("title"), "year": row.get("year"),
            "title_norm": _title_norm(row.get("title")),
            "doi": _doi(row.get("doi")), "pmid": row.get("pmid"), "journal": row.get("journal"),
            "authors": meta.get("authors"), "license": lic or ("unknown" if meta else None),
            "license_source": meta.get("license_source"), "oa_status": row.get("oa_status"),
            "pdf_source": meta.get("pdf_source"),
            "has_pdf": (self.pdir / f"{stem}.pdf").is_file(),
            "has_fulltext": (self.edir / f"{stem}_extracted.tei.xml").is_file(),
            "has_metadata": bool(meta)})})
        return key

    def license(self, stem: str) -> str:
        return str(self.meta(stem).get("license") or "unknown")


def collect(drug_dir: Path) -> dict:
    """Everything the graph holds for one drug, as row lists — reads files, writes nothing."""
    d = Path(drug_dir).resolve()
    slug, pdir, edir = d.name, d / "papers", d / "extracted"
    man = paths.load_manifest(d)
    rows = sqlite_export.drug_rows(d) or {"records": []}
    name = man.get("generic_name") or man.get("common_name") or paths.entity_name(d)
    from pharmacolib import publish_profile as pp
    # The public build holds nothing from DrugBank's full database: no product names other
    # than EMA's, categories, groups, molecule type, prose passages or about-sentences
    # resting on DrugBank facts (publish_profile). The local build holds everything.
    with_drugbank = pp.drugbank_allowed()
    g: dict = {k: [] for k in (
        "atc", "categories", "papers", "tables", "chunks", "chunk_tables", "compounds",
        "records", "parameters", "qcodes", "evidence", "reported_in", "checks", "genes",
        "for_gene", "modifies", "driven_by", "driven_by_paper", "models", "emitted_as",
        "simulations", "claims", "based_on", "screened", "measures", "of_compound",
        "figures", "chunk_figures", "drug_chunks", "claim_text", "guidelines",
        "guideline_chunks", "annotations", "annotation_chunks", "references")}
    g["slug"] = slug
    g["drug"] = _clean({
        "slug": slug, "generic_name": name, "is_toxin": slug.startswith("toxin_"),
        "atc_codes": man.get("atc_codes"), "brands": sqlite_export._published_brands(man, d)[:30],
        "synonyms": (man.get("synonyms") or [])[:30],
        "drugbank_id": man.get("drugbank_id"), "chembl_id": man.get("chembl_id"),
        "pubchem_cid": man.get("pubchem_compound_id"), "unii": man.get("unii"),
        "rxcui": man.get("rxcui"), "kegg_id": man.get("kegg_drug_id"),
        "inchikey": man.get("inchikey"), "smiles": man.get("smiles"),
        "formula": man.get("molecular_formula"), "molecular_weight": _num(man.get("molecular_weight")),
        "molecule_type": man.get("molecule_type") if with_drugbank else None,
        "groups": man.get("drugbank_groups") if with_drugbank else None,
        "eu_status": man.get("eu_status"), "ema_products": man.get("ema_product_numbers")})
    paper = _Paper(g, slug, pdir, edir)

    # drug-level context: ATC, DrugBank categories, the about-sentences and their basis
    atc_seen = set()
    for code in man.get("atc_codes") or []:
        for row in _atc_chain(str(code)):
            if row["code"] not in atc_seen:
                atc_seen.add(row["code"])
                g["atc"].append(row)
    g["atc_codes"] = [str(c) for c in man.get("atc_codes") or []]
    g["categories"] = (sorted({str(c) for c in man.get("categories") or [] if c})
                       if with_drugbank else [])
    from pharmacolib import drug_about
    about = drug_about.published_about(d)
    for i, s in enumerate(about.get("sentences") or []):
        if not isinstance(s, dict) or not s.get("text"):
            continue
        key = f"{slug}|about|{i}"
        g["claims"].append({"props": _clean({
            "key": key, "drug_slug": slug, "kind": "about", "text": s.get("text"),
            "question": s.get("question"), "basis": s.get("basis"),
            "verified": about.get("verified"), "status": about.get("status"),
            "written_by": (about.get("written_by") or {}).get("model"),
            "written_at": about.get("at")})})
        for b in _list(s.get("basis")):
            source, _, field = str(b).partition(".")
            g["based_on"].append({"a": key, "b": source.lower(), "props": {"field": field or None}})

    # DrugBank's prose about the drug, as export.knowledge_sqlite cuts it into passages; an
    # about-sentence based on a DrugBank field points at that field's passages
    db = ksql._yaml(d / "sources" / "drugbank.yaml") if with_drugbank else {}
    if with_drugbank and (d / "sources" / "drugbank.xml").is_file():
        db = {**db, **ksql._drugbank_xml(d / "sources" / "drugbank.xml")}
    dbid = db.get("drugbank_id") or man.get("drugbank_id")
    by_field: dict[str, list[str]] = {}
    for field, label in ksql.DRUGBANK_FIELDS:
        text = ksql._clean(db.get(field))
        if len(text) < 20:
            continue
        for i, piece in enumerate(ksql._chunks(text), 1):
            key = f"{slug}|drugbank|{field}|{_sha(piece)}"
            by_field.setdefault(field, []).append(key)
            g["drug_chunks"].append({"key": key, "source": "drugbank", "props": _clean({
                "key": key, "kind": "drugbank", "section": field, "section_type": "drugbank",
                "ord": i, "title": f"{name} — {label}", "text": piece, "n_char": len(piece),
                "text_sha": _sha(piece), "source": f"DrugBank {dbid}" if dbid else "DrugBank",
                "url": f"https://go.drugbank.com/drugs/{dbid}" if dbid else None,
                "license": DRUGBANK_LICENSE, "open_text": True})})
    for row in g["based_on"]:
        if row["b"] == "drugbank":
            g["claim_text"] += [{"a": row["a"], "b": k, "props": {"field": row["props"]["field"]}}
                                for k in by_field.get(row["props"]["field"] or "", [])]

    # ClinPGx guideline annotations (CPIC, DPWG, …) and level 1A-2B clinical annotations that
    # name the drug — shared nodes, the drug's own link is FOR_DRUG
    names = {str(x).strip().lower() for x in [name, man.get("drugbank_name"),
                                              *(man.get("synonyms") or [])] if x}
    guides, clinical = _clinpgx_index(str(_clinpgx_dir()))
    for found, nodes, texts, kind in ((guides, "guidelines", "guideline_chunks", "guideline"),
                                      (clinical, "annotations", "annotation_chunks", "clinical")):
        seen = set()
        for n in sorted(names):
            for row in found.get(n, []):
                if row["id"] in seen:
                    continue
                seen.add(row["id"])
                g[nodes].append({"id": row["id"], "genes": row["genes"], "props": row["props"]})
                g["genes"] += row["genes"]
                title = row["props"].get("name") or (
                    f"{', '.join(row['genes'])} {row['props'].get('variants') or ''} — "
                    f"{row['props'].get('phenotype_category') or ''} (ClinPGx clinical "
                    f"annotation, level {row['props'].get('level')})")
                for i, piece in enumerate(ksql._chunks(row["text"]), 1):
                    key = f"clinpgx|{row['id']}|{_sha(piece)}"
                    g[texts].append({"key": key, "of": row["id"], "props": _clean({
                        "key": key, "kind": kind, "section": row["props"].get("source") or kind,
                        "section_type": kind, "ord": i, "title": title, "text": piece,
                        "n_char": len(piece), "text_sha": _sha(piece),
                        "source": f"ClinPGx {row['id']}", "url": row["props"].get("url"),
                        "license": CLINPGX_LICENSE, "open_text": True})})

    # every paper the drug files, and its text: passages, captions, tables, charts, abstracts
    for f in sorted(pdir.glob("*_metadata.yaml")):
        paper(f.name[:-len("_metadata.yaml")])
    tables: dict[str, dict[str, tuple[str, ts.Table]]] = {}
    for stem in sorted({*paper.keys, *(rag_chunk._stem_of(f, "_extracted.tei")
                                        for f in edir.glob("*_extracted.tei.xml"))}
                       if edir.is_dir() else paper.keys):
        pkey, lic = paper(stem), paper.license(stem)
        by_label: dict[str, str] = {}
        tmap = tables.setdefault(stem, {})
        tei = edir / f"{stem}_extracted.tei.xml"
        for t in (_tei_tables(tei, stem) if tei.is_file() else []):
            key = f"{pkey}|{t.id}"
            label = v2._table_label(t.caption)
            if label:
                by_label.setdefault(label, key)
            tmap[t.id] = (key, t)
            g["tables"].append({"key": key, "paper": pkey, "props": {
                "key": key, "table_id": t.id, "ids": [t.id], "label": label or None,
                "caption": t.caption, "note": t.note, "text": _grid_text(t),
                "headers": ts.headers(t), "n_rows": len(t.rows), "kind": ts.table_kind(t),
                "source_files": [t.source_file], "license": lic,
                "open_text": bool(OPEN_LICENSE.match(lic))}})
        for t, ids, md in (_extracted_tables(edir, stem) if edir.is_dir() else []):
            label = v2._table_label(t.caption)
            key = by_label.get(label) if label else None
            if key:          # the same printed table as a TEI one: one node, both ids
                node = next(x for x in g["tables"] if x["key"] == key)["props"]
                node["ids"] = list(dict.fromkeys(node["ids"] + ids))
                node["source_files"] = node["source_files"] + [t.source_file]
                node["text"] = md[:8000] or node["text"]
            else:
                key = f"{pkey}|{ids[0]}"
                g["tables"].append({"key": key, "paper": pkey, "props": {
                    "key": key, "table_id": ids[0], "ids": ids, "label": label or None,
                    "caption": t.caption, "note": t.note, "text": md[:8000] or _grid_text(t),
                    "headers": ts.headers(t), "n_rows": len(t.rows), "kind": ts.table_kind(t),
                    "source_files": [t.source_file], "license": lic,
                    "open_text": bool(OPEN_LICENSE.match(lic))}})
            for i in ids:
                tmap.setdefault(i, (key, t))
        # a table's caption passage belongs to that table (figure captions cannot be matched
        # to the extracted images reliably, so they stay with the paper)
        for ident, kind, text in (_captions(tei) if tei.is_file() else []):
            if kind == "table" and ident in tmap:
                g["chunk_tables"].append({"a": f"{pkey}|caption|{_sha(text)}",
                                          "b": tmap[ident][0], "props": {}})
        g["figures"] += _figures(edir, stem, pkey, lic) if edir.is_dir() else []
        # what the paper cites: one Reference node per entry of its parsed reference list
        refs = _references(tei) if tei.is_file() else []
        if refs:
            node = next(x for x in g["papers"] if x["key"] == pkey)["props"]
            node["n_references"] = len(refs)
            own = {node.get("doi"), node.get("pmid"), node.get("title_norm")} - {None}
            g["references"] += [{"a": pkey, "id": r["id"], "props": r} for r in refs
                                if not own & {r.get("doi"), r.get("pmid"), r.get("title_norm")}]
    for row in g["tables"]:
        row["props"] = _clean(row["props"])
    figure_of = {(f["paper"], f["image"]): f["key"] for f in g["figures"]}

    chunks_by_stem: dict[str, list[dict]] = {}
    seen_chunks: set[str] = set()
    counters: dict[tuple, int] = {}
    raw = [c for c in rag_chunk.chunks_for_drug(d) if c["kind"] in TEXT_KINDS]
    with_abstract = {c["stem"] for c in raw if c["kind"] == "abstract"}
    for stem in sorted(paper.keys):
        abstract = paper.meta(stem).get("abstract")
        if abstract and stem not in with_abstract:
            raw += [dict(kind="abstract", drug_slug=slug, stem=stem, section="abstract", text=t)
                    for t in rag_chunk._split(str(abstract))]
    tei_types: dict[str, list] = {}
    tei_pos: dict[str, int] = {}

    def fulltext_type(stem: str, heading: str | None) -> str:
        """The section type of the TEI div a fulltext chunk came from: rag.chunk emits them in
        div order, so the next div with the chunk's heading is its own."""
        if stem not in tei_types:
            tei_types[stem] = _tei_section_types(edir / f"{stem}_extracted.tei.xml")
        divs, i = tei_types[stem], tei_pos.get(stem, 0)
        hit = next((j for j in range(i, len(divs)) if divs[j][0] == heading),
                   next((j for j, (h, _) in enumerate(divs) if h == heading), None))
        if hit is None:
            return section_type("fulltext", heading)
        tei_pos[stem] = hit
        return divs[hit][1]

    for c in raw:
        stem, kind, text = c["stem"], c["kind"], c["text"]
        stype = (fulltext_type(stem, c.get("section")) if kind == "fulltext"
                 else section_type(kind, c.get("section")))
        pkey = paper(stem)
        key = f"{pkey}|{kind}|{_sha(text)}"
        if key in seen_chunks:
            continue
        seen_chunks.add(key)
        counters[(stem, kind)] = counters.get((stem, kind), 0) + 1
        lic = paper.license(stem)
        g["chunks"].append({"key": key, "paper": pkey, "props": _clean({
            "key": key, "kind": kind, "stem": stem, "section": c.get("section"),
            "section_type": stype, "ord": counters[(stem, kind)], "text": text,
            "n_char": len(text), "text_sha": _sha(text), "asset_path": _rel(c.get("asset_path")),
            "license": lic, "open_text": bool(OPEN_LICENSE.match(lic))})})
        chunks_by_stem.setdefault(stem, []).append(
            {"key": key, "kind": kind, "section_type": stype, "norm": _norm(text),
             "compact": re.sub(r"[^a-z0-9]", "", text.lower())})
        if kind == "table" and c.get("section"):
            hit = tables.get(stem, {}).get(f"{stem}_{c['section']}")
            if hit:
                g["chunk_tables"].append({"a": key, "b": hit[0], "props": {}})
        if kind == "chart" and c.get("asset_path"):
            fig = figure_of.get((pkey, Path(c["asset_path"]).name))
            if fig:
                g["chunk_figures"].append({"a": key, "b": fig, "props": {}})
    # a caption link stands only where its passage exists (rag.chunk keeps captions ≥ 40 chars)
    g["chunk_tables"] = [e for e in g["chunk_tables"] if e["a"] in seen_chunks]

    # screening decisions: why a paper was or was not taken, per domain
    drug_key = slug
    for fname, domain in SCREEN_FILES:
        for stem, v in sorted(_yaml(pdir / fname).items()):
            if not isinstance(v, dict):
                continue
            props = {"domain": domain}
            if domain == "species":
                props.update(verdict=v.get("species") or v.get("answer"), reason=v.get("evidence"),
                             p_nonhuman=_num(v.get("p_nonhuman")),
                             evidence_found=v.get("evidence_found"), scored_at=v.get("written_at"),
                             written_by=(v.get("written_by") or {}).get("model"))
            elif domain.endswith("_screen"):
                for k in ("population", "condition", "n_subjects", "age_class", "is_poppk",
                          "software", "primary_analyte", "final_table_hint", "has_exposure_response",
                          "is_poppd", "model_family", "paper_class", "effect_direction",
                          "effect_basis", "screened_at"):
                    if k in v:
                        props[k] = v[k]
                props["genes"] = [x.get("gene") for x in v.get("genes") or [] if isinstance(x, dict)]
                props["responses"] = [x.get("name") for x in v.get("responses") or []
                                      if isinstance(x, dict)]
                props["compounds"] = [x.get("name") for x in v.get("compounds") or []
                                      if isinstance(x, dict)]
            else:
                props.update(verdict=v.get("verdict"), relevant=v.get("relevant"),
                             relevance=_num(v.get("relevance")),
                             extractability=_num(v.get("extractability")),
                             reason=str(v.get("reason") or "")[:4000] or None,
                             text_source=v.get("text_source"), species=v.get("species"),
                             p_nonhuman=_num(v.get("p_nonhuman")), pd_tier=v.get("pd_tier"),
                             quantitative=v.get("quantitative"), scored_at=v.get("scored_at"))
            g["screened"].append({"a": paper(str(stem)), "b": drug_key, "props": _clean(props)})

    # compounds: the drug, what records measure, what parameters describe, metabolites
    compounds: dict[str, dict] = {}

    def compound(cname, role=None, **extra) -> str | None:
        cname = re.sub(r"\s+", " ", str(cname or "")).strip()
        if not cname:
            return None
        key = f"{slug}|{cname.lower()}"
        c = compounds.setdefault(key, {"key": key, "drug_slug": slug, "name": cname, "role": None})
        if role and not c.get("role"):
            c["role"] = role
        for k, v in extra.items():
            if v is not None and c.get(k) is None:
                c[k] = v
        return key

    compound(name, "parent")
    for v in _yaml(pdir / "_screenv2.yaml").values():
        for x in (v or {}).get("compounds") or [] if isinstance(v, dict) else []:
            if isinstance(x, dict):
                compound(x.get("name"), x.get("role"))

    # records, their parameters and the evidence each value cites
    facts = _Facts()
    validate = {"pk": _yaml(pdir / "_validatev2.yaml"), "pd": _yaml(pdir / "_validatepd.yaml"),
                "pgx": _yaml(pdir / "_validatepgx.yaml")}
    review = _yaml(pdir / "_reviewv2.yaml")
    truth = (_yaml(pdir / "_crosstruth.yaml").get("results") or {})
    # which table reader wrote a paper's cell locators: pk.table_semantics stamps its version;
    # older transcripts carry none, and their locators may address a transposed view
    parser_version = {}
    for tstem, t in _yaml(pdir / "_transcribev2.yaml").items():
        recs = (t or {}).get("records") if isinstance(t, dict) else None
        if isinstance(recs, list) and recs:
            vs = [r.get("table_parser_version") for r in recs
                  if isinstance(r, dict) and r.get("table_parser_version") is not None]
            parser_version[str(tstem)] = max(vs) if vs else "legacy"
    pk_by_stem: dict[str, str] = {}
    for r in rows["records"]:
        if r["domain"] == "pk":
            pk_by_stem.setdefault(r["stem"], f"{slug}|pk|{r['uid']}")
    pd_models = {}
    for f in sorted((d / "models" / "modelica" / "pd").glob("*.deviation.json")):
        try:
            dev = json.loads(f.read_text(encoding="utf-8"))
        except Exception:
            continue
        if dev.get("record") and dev.get("model_id"):
            pd_models.setdefault(str(dev["record"]), dev)

    for r in rows["records"]:
        src, dom, stem = r["src"], r["domain"], r["stem"]
        rkey = f"{slug}|{dom}|{r['uid']}"
        pkey = paper(stem)
        cc = src.get("cross_check") or {}
        sp = src.get("study_population") or {}
        prov = src.get("provenance") or {}
        doses = src.get("doses") if isinstance(src.get("doses"), dict) else {}
        vkey = stem if dom == "pk" else r["uid"]
        val = (validate[dom].get(vkey) or {}).get(sqlite_export._VALIDATION_KEY[dom]) or {}
        props = {
            "key": rkey, "uid": r["uid"], "domain": dom, "drug_slug": slug, "stem": stem,
            "scenario": r["scenario"], "population": r["population"],
            "measured_compound": r["measured_compound"], "parameterization": r["parameterization"],
            "topology_template": r["topology_template"], "status": r["status"],
            "route_to": r["route_to"], "model_id": r["model_id"],
            "blocking_reasons": [str(x) for x in val.get("blocking_reasons") or []],
            "validation_scores": val.get("scores"),
            "interpret_status": src.get("status"), "model_stage": src.get("model_stage"),
            "provenance_source": prov.get("source"), "extraction_model": prov.get("model"),
            "interpretation_flags": [str(x) for x in _list(src.get("interpretation_flags"))],
            "reliability": cc.get("reliability"), "agreement_rate": _num(cc.get("agreement_rate")),
            "secondary_model": cc.get("secondary_model"),
            "n_disagreements": len(cc.get("disagreements") or []) if cc else None,
            "disagreements": [f"{x.get('path')}: {x.get('primary')} vs {x.get('secondary')}"
                              for x in cc.get("disagreements") or [] if isinstance(x, dict)],
            "population_label": sp.get("label"), "age_class": sp.get("age_class"),
            "condition": sp.get("condition"), "n_subjects": sp.get("n_subjects"),
            "species": sp.get("species") or prov.get("species"),
            "dosing_evidence": doses.get("evidence"),
            "residual_error": [f"{x.get('target')}={x.get('value')}" for x in
                               src.get("residual_error") or [] if isinstance(x, dict)]}
        if dom == "pk":
            rv = (review.get(f"{stem}::{r['scenario'] or 'reference'}") or {}).get("review") or {}
            props.update({
                "review_status": rv.get("final_status"), "review_route_to": rv.get("route_to"),
                "review_scores": rv.get("scores"),
                "review_blocking": [str(x) for x in rv.get("blocking_reasons") or []],
                "review_advisory": [str(x) for x in rv.get("advisory_reasons") or []],
                "reviewed_by": rv.get("reviewed_by"),
                "reviewer_summary": (rv.get("reviewer_guidance") or {}).get("summary"),
                "table_parser_version": parser_version.get(stem)})
            for c in rv.get("checks") or []:
                if isinstance(c, dict) and c.get("id"):
                    g["checks"].append({"a": rkey, "b": str(c["id"]), "props": _clean({
                        "stage": "review", **{k: c.get(k) for k in (
                            "status", "kind", "note", "expected", "obtained", "ratio",
                            "tolerance", "scenario")}})})
            tc = ((truth.get(stem) or {}).get("cross_check")) or {}
            if tc:
                props.update({"truth_reliability": tc.get("reliability"),
                              "truth_matched": tc.get("matched"),
                              "truth_param_count": tc.get("truth_param_count"),
                              "truth_false_positives": tc.get("false_positives"),
                              "truth_agreement_rate": _num(tc.get("agreement_rate"))})
        elif dom == "pd":
            resp = src.get("response") if isinstance(src.get("response"), dict) else {}
            props.update({**r["pd"], "effect_direction": src.get("effect_direction"),
                          "template_id": src.get("template_id"),
                          "paper_class": src.get("paper_class"),
                          "model_statement": src.get("model_statement"),
                          "response_loinc": resp.get("loinc") or None,
                          "response_type": resp.get("type")})
            drv = (src.get("driver") or {})
            kind, pk_stem = drv.get("kind"), drv.get("pk_stem")
            if pk_stem and pk_stem in pk_by_stem:
                g["driven_by"].append({"a": rkey, "b": pk_by_stem[pk_stem],
                                       "props": _clean({"kind": kind})})
            elif pk_stem:
                g["driven_by_paper"].append({"a": rkey, "b": paper(str(pk_stem)),
                                             "props": _clean({"kind": kind})})
        else:
            props.update({**r["pgx"], "form": src.get("form"),
                          "quantitative": src.get("quantitative"),
                          "evidence_type": src.get("evidence_type"),
                          "phenotype_system": src.get("phenotype_system"),
                          "combination": src.get("combination")})
            gene = r["pgx"]["gene"]
            if gene:
                g["genes"].append(gene)
                g["for_gene"].append({"a": rkey, "b": gene, "props": {}})
            if r["pgx"]["target_parameter_id"]:
                g["qcodes"].append(r["pgx"]["target_parameter_id"])
                g["modifies"].append({"a": rkey, "b": r["pgx"]["target_parameter_id"], "props": {}})
        for c in val.get("checks") or []:
            if isinstance(c, dict) and c.get("id"):
                g["checks"].append({"a": rkey, "b": str(c["id"]), "props": _clean({
                    "stage": "validate", **{k: c.get(k) for k in (
                        "status", "note", "expected", "obtained", "ratio", "tolerance")}})})
        g["records"].append({"key": rkey, "label": {"pk": "PK", "pd": "PD", "pgx": "PGx"}[dom],
                             "paper": pkey, "props": _clean(props)})

        for cn in _list(r["measured_compound"]):
            ck = compound(cn)
            if ck:
                g["measures"].append({"a": rkey, "b": ck, "props": {}})
        for cname, mm in (src.get("molar_masses") or {}).items() if isinstance(
                src.get("molar_masses"), dict) else []:
            if isinstance(mm, dict):
                compound(cname, None, g_per_mol=_num(mm.get("g_per_mol")),
                         pubchem_cid=mm.get("pubchem_cid"), formula=mm.get("formula"))
        for m in src.get("metabolites") or [] if isinstance(src.get("metabolites"), list) else []:
            if isinstance(m, dict):
                compound(m.get("name"), "metabolite", formed_from=m.get("formed_from"))

        # models the engineer emitted for this record, and what they simulate
        mid = r["model_id"] or (pd_models.get(r["uid"]) or {}).get("model_id")
        if mid:
            mdir = d / "models"
            formats = sorted({f.relative_to(mdir).parts[0] for f in mdir.rglob(f"*{mid}*")
                              if f.is_file() and not f.name.startswith("run_")}) \
                if mdir.is_dir() else []
            dev = _yaml_json(mdir / "modelica" / f"{mid}.deviation.json") if dom == "pk" \
                else pd_models.get(r["uid"]) or {}
            g["models"].append({"props": _clean({
                "model_id": mid, "drug_slug": slug, "kind": "pk" if dom == "pk" else "pd_sweep",
                "formats": formats,
                "needs_review": (mdir / "modelica" / "_needs_review" / f"{mid}.mo").is_file(),
                "n_deviations": len(dev.get("deviations") or []) if dev else None,
                "deviations": [str(x)[:300] for x in dev.get("deviations") or []] if dev else None})})
            g["emitted_as"].append({"a": rkey, "b": mid, "props": {}})
            sim = _yaml_json(d / "sim" / f"{mid}.json")
            if sim:
                dm = sim.get("derived_metrics") or {}
                g["simulations"].append({"model": mid, "props": _clean({
                    "model_id": mid, "drug_slug": slug,
                    "variable": (sim.get("series") or {}).get("variable"), "units": "SI",
                    **{k: _num(v) for k, v in dm.items() if _num(v) is not None}})})

        for i, p in enumerate(r["parameters"]):
            ps = p["src"]
            qkey = f"{rkey}#{i}"
            iiv = ps.get("iiv") if isinstance(ps.get("iiv"), dict) else {}
            borrowed = bool(p["origin_stem"]) and p["origin_stem"] != stem
            g["parameters"].append({"key": qkey, "record": rkey, "props": _clean({
                "key": qkey, **{c: p[c] for c in sqlite_export._PARAM_COLS},
                "label_verbatim": ps.get("label_verbatim"), "symbol": ps.get("symbol"),
                "link_confidence": _num(ps.get("link_confidence")),
                "value_kind": ps.get("value_kind"), "value_expression": ps.get("value_expression"),
                "ci_low": _num(ps.get("ci_low")), "ci_high": _num(ps.get("ci_high")),
                "category_id": ps.get("category_id"), "quote": ps.get("quote"),
                "unit_system": ps.get("unit_system"), "iiv_value": _num(iiv.get("value")),
                "iiv_rse_percent": _num(iiv.get("rse_percent")), "iiv_source": iiv.get("source"),
                "source": [str(s) for s in _list(ps.get("source"))], "borrowed": borrowed})})
            if p["parameter_id"]:
                g["qcodes"].append(p["parameter_id"])
            ck = compound(p["compound"])
            if ck:
                g["of_compound"].append({"a": qkey, "b": ck, "props": {}})
            if borrowed:
                g["reported_in"].append({"a": qkey, "b": paper(p["origin_stem"]),
                                         "props": {"borrowed": True}})
            g["evidence"] += _evidence(qkey, ps, stem, p["origin_stem"], paper, tables,
                                       chunks_by_stem, facts)

    g["compounds"] = [{"props": _clean(c)} for c in compounds.values()]
    g["genes"] = sorted(set(g["genes"]))
    g["qcodes"] = [{"parameter_id": q, "props": _clean({"parameter_id": q, **_qcodes().get(q, {})})}
                   for q in sorted(set(g["qcodes"]))]
    g["counts"] = {k: len(v) for k, v in g.items() if isinstance(v, list)}
    return g


def _yaml_json(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}
    return data if isinstance(data, dict) else {}


def _evidence(qkey: str, ps: dict, stem: str, origin_stem: str | None, paper, tables: dict,
              chunks_by_stem: dict, facts: _Facts) -> list[dict]:
    """SUPPORTED_BY rows for one parameter: one per locator in its `source`."""
    value = ps.get("value")
    names = [ps.get("name"), ps.get("parameter_name"), ps.get("symbol"), ps.get("label_verbatim")]
    out, cited = [], []
    for s in _list(ps.get("source")):
        s = str(s)
        m = CELL_RE.fullmatch(s)
        if m:
            edge, hit = _cell_edge(qkey, s, m, value, origin_stem or stem, stem, paper, tables,
                                   facts)
            out.append(edge)
            if hit is not None and hit not in cited:
                cited.append(hit)
            continue
        where_stem, _, where = s.rpartition(":")
        where_stem = where_stem or origin_stem or stem
        if where.startswith("pdv") and ps.get("quote"):
            out.append(_quote_edge(qkey, s, where_stem, ps.get("quote"), value, names, paper,
                                   chunks_by_stem))
        else:
            out.append(_prose_edge(qkey, s, where_stem, where, value, names, paper, chunks_by_stem))
    if cited and not any(e["props"].get("value_match") for e in out):
        out += _value_in_tables(qkey, value, cited, facts)
    return _row_context(out)


def _row_context(edges: list[dict]) -> list[dict]:
    """A cited cell that holds the value makes the other cells cited in its table row context.

    The transcript cites a whole row: ribociclib Samant_2018 Cmax 792 cites the row's Cmax,
    Tmax, AUC and t1/2 cells. Only the cell holding 792 is evidence for Cmax; the rest keep
    their edge (cell text, header, role — a popPK row's bootstrap and CI cells stay visible)
    with method cited_row_context and value_match null instead of false. A parameter whose
    cited cells all miss keeps them as cited_cell, value_match false: a real disagreement."""
    rows = {(e["b"], e["props"].get("row")) for e in edges
            if e["props"].get("method") == "cited_cell" and e["props"].get("value_match")}
    for e in edges:
        p = e["props"]
        if (p.get("method") == "cited_cell" and not p.get("value_match")
                and (e["b"], p.get("row")) in rows):
            p["method"] = "cited_row_context"
            p.pop("value_match", None)
            p.pop("verified", None)
    return edges


def _readings(parsed: dict, fallback=None) -> list:
    """The numbers a parsed cell can hold. '1,350' is both 1350 and 1.350 to the reader, which
    leaves the choice to the record (ambiguous_numeric_format); a match against either counts."""
    if "ambiguous_numeric_format" in (parsed.get("issues") or []):
        printed = (parsed.get("printed") or "").split()[0]
        return [printed.replace(",", ""), printed.replace(",", ".")]
    v = parsed.get("value") or fallback
    return [v] if v is not None else []


def _cell_props(table: ts.Table, source: str, col: int, value, facts: _Facts) -> dict:
    """What one table cell is: its text, column header and role, and whether it holds `value`."""
    fact = facts.get(table).get(source) or {}
    cell = table.source_text(source)
    role, role_from = fact.get("column_role"), "table_semantics"
    stacked = facts.stacked_header(table, col)
    if role in (None, "unknown") and stacked:
        # the same role rules (pk.table_semantics), applied to the stacked header
        role, role_from = ts._column_role(stacked), "stacked_header"
    hdrs = facts.headers(table)
    header = (" / ".join(p["text"] for p in stacked) or fact.get("column_path")
              or (hdrs[col] if col < len(hdrs) else None))
    parsed = ts.number(cell) or {}
    # empty: no text and nothing table_semantics read for it (a row-spanned value can stand
    # in a cell whose own text is blank, and still match)
    empty = not (cell or "").strip() and not _readings(parsed, fact.get("value"))
    # a parameter without a value (not_reported) neither matches nor contradicts a cell, and
    # neither does an empty cell
    match = (None if _num(value) is None or empty
             else any(_same_number(r, value) for r in _readings(parsed, fact.get("value"))))
    bound = any(_same_number(b, value) for b in (parsed.get("interval") or fact.get("interval") or []))
    return {"cell_text": cell, "column_header": header, "column_role": role,
            "role_from": role_from if role else None, "statistic": fact.get("statistic"),
            "value_match": match, "interval_bound_match": bound or None,
            "empty_cell": empty or None}


def _cell_edge(qkey, s, m, value, stem, record_stem, paper, tables, facts) -> tuple[dict, tuple | None]:
    """The edge for a cited cell, and the (table key, table) it resolved to."""
    tid, part = m["tid"], m["part"]
    row, col = int(m["row"]), int(m["col"])
    hit = tables.get(stem, {}).get(tid) or tables.get(record_stem, {}).get(tid)
    if hit is None:   # a table id of another paper filed under this drug, when it is unique
        found = [t for tm in tables.values() for i, t in tm.items() if i == tid]
        hit = found[0] if len(found) == 1 else None
    props = {"kind": "table_cell", "method": "cited_cell", "source": s, "table_id": tid,
             "locator": f"{part}{row}:col{col}", "row": row, "col": col}
    if hit is None:
        return {"a": qkey, "target": "Paper", "b": paper(stem),
                "props": _clean({**props, "resolved": False, "verified": False})}, None
    cell = _cell_props(hit[1], s, col, value, facts)
    return {"a": qkey, "target": "Table", "b": hit[0], "props": _clean({
        **props, "resolved": True, **cell, "verified": cell["value_match"]})}, hit


def _value_in_tables(qkey, value, cited: list[tuple], facts: _Facts) -> list[dict]:
    """When no cited cell holds the value, look for it in the cited tables.

    Locators written before pk.table_semantics (records without table_parser_version) address
    a transposed view of a table whose columns are the parameters: Brown_1998 cites
    'Brown_1998_table_3:row0:col2' for tlag 0.31, which is printed at row1:col1. A cell found
    this way is linked with method 'value_in_cited_table', never as the cited cell; a value
    printed in several cells is not linked to any of them."""
    found = []
    for tkey, table in cited:
        for ri, row in enumerate(table.rows):
            for ci, text in enumerate(row):
                if ci and any(_same_number(r, value) for r in _readings(ts.number(text) or {})):
                    found.append((tkey, table, table.source(ri, ci), ci))
    if len(found) != 1:
        return [{"a": qkey, "target": "Table", "b": cited[0][0], "props": _clean({
            "kind": "table_cell", "method": "value_in_cited_table", "n_matches": len(found),
            "resolved": True, "verified": False})}] if cited else []
    tkey, table, source, col = found[0]
    m = CELL_RE.fullmatch(source)
    return [{"a": qkey, "target": "Table", "b": tkey, "props": _clean({
        "kind": "table_cell", "method": "value_in_cited_table", "n_matches": 1,
        "source": source, "table_id": table.id,
        "locator": f"{m['part']}{m['row']}:col{m['col']}" if m else None,
        "resolved": True, **_cell_props(table, source, col, value, facts), "verified": True})}]


def _search(chunks: list[dict], value, names, prefer: tuple) -> tuple[dict | None, int, bool]:
    """(best passage holding the number, how many hold it, label found there)."""
    rx = _value_re(value)
    if rx is None or not chunks:
        return None, 0, False
    ordered = sorted(chunks, key=lambda c: 0 if c["section_type"] in prefer else 1)
    hits = [c for c in ordered if rx.search(c["norm"])]
    if not hits:
        return None, 0, False
    labelled = [c for c in hits if _label_found(c["compact"], names)]
    best = (labelled or hits)[0]
    return best, len(hits), bool(labelled)


def _prose_edge(qkey, s, stem, where, value, names, paper, chunks_by_stem) -> dict:
    prefer = PROSE_SECTIONS.get(where, ())
    kind = "review" if where == "review" else "abstract" if where == "abstract" else "prose"
    best, n, label = _search(chunks_by_stem.get(stem, []), value, names, prefer)
    base = {"kind": kind, "source": s, "section": where}
    if best is None:
        return {"a": qkey, "target": "Paper", "b": paper(stem),
                "props": _clean({**base, "verified": False, "method": "value_not_found"})}
    return {"a": qkey, "target": "Chunk", "b": best["key"], "props": _clean({
        **base, "method": "value_in_section" if best["section_type"] in prefer else
        "value_in_paper", "section_type": best["section_type"], "n_matches": n,
        "label_found": label, "verified": label})}


def _quote_edge(qkey, s, stem, quote, value, names, paper, chunks_by_stem) -> dict:
    q = _norm(quote)
    rx = _value_re(value)
    base = {"kind": "quote", "source": s, "quote": quote,
            "value_in_quote": bool(rx and rx.search(q))}
    chunks = chunks_by_stem.get(stem, [])
    best = next((c for c in chunks if len(q) >= 8 and q in c["norm"]), None)
    if best is not None:
        return {"a": qkey, "target": "Chunk", "b": best["key"], "props": _clean({
            **base, "method": "quote_in_chunk", "section_type": best["section_type"],
            "verified": base["value_in_quote"]})}
    best, n, label = _search(chunks, value, names, ())
    if best is not None:
        return {"a": qkey, "target": "Chunk", "b": best["key"], "props": _clean({
            **base, "method": "value_in_paper", "quote_found": False,
            "section_type": best["section_type"], "n_matches": n, "label_found": label,
            "verified": False})}
    return {"a": qkey, "target": "Paper", "b": paper(stem),
            "props": _clean({**base, "method": "quote_not_found", "verified": False})}


def summarize(g: dict) -> dict:
    """What the evidence links say: how many values point at the cell they came from, how
    many of those cells are not a point estimate, how many prose values were found."""
    cells = [e["props"] for e in g["evidence"] if e["props"].get("kind") == "table_cell"]
    matched = [p for p in cells if p.get("value_match")]
    by_param: dict[str, list] = {}
    for e in g["evidence"]:
        if e["props"].get("kind") == "table_cell":
            by_param.setdefault(e["a"], []).append(e["props"])
    params_with_cells = len(by_param)

    def any_match(ps, method):
        return any(p.get("value_match") and p.get("method") == method for p in ps)
    params_matched = sum(1 for v in by_param.values() if any_match(v, "cited_cell"))
    params_found = sum(1 for v in by_param.values() if any_match(v, "value_in_cited_table"))
    non_estimate = sorted({e["a"] for e in g["evidence"]
                           if e["props"].get("kind") == "table_cell" and e["props"].get("value_match")
                           and e["props"].get("column_role") not in ESTIMATE_ROLES})
    prose = [e["props"] for e in g["evidence"] if e["props"].get("kind") in
             ("prose", "abstract", "review", "quote")]
    roles: dict[str, int] = {}
    for p in matched:
        roles[str(p.get("column_role"))] = roles.get(str(p.get("column_role")), 0) + 1
    return {"table_cell_edges": len(cells), "unresolved_tables": sum(1 for p in cells
                                                                    if not p.get("resolved")),
            "params_with_cells": params_with_cells, "params_value_in_a_cited_cell": params_matched,
            "params_value_found_elsewhere_in_cited_table": params_found,
            "params_value_not_in_cited_tables": params_with_cells - params_matched - params_found,
            "cited_cells_contradicting": sum(1 for p in cells if p.get("method") == "cited_cell"
                                             and p.get("value_match") is False),
            "cited_row_context": sum(1 for p in cells if p.get("method") == "cited_row_context"),
            "cited_cells_empty": sum(1 for p in cells if p.get("empty_cell")),
            "matched_cell_roles": roles, "params_from_non_estimate_column": len(non_estimate),
            "non_estimate_examples": non_estimate[:5],
            "prose_edges": len(prose), "prose_verified": sum(1 for p in prose if p.get("verified")),
            "prose_to_paper_only": sum(1 for p in prose if p.get("method", "").endswith("not_found"))}


# ── write ─────────────────────────────────────────────────────────────────────

SCHEMA = [
    "CREATE CONSTRAINT drug_slug IF NOT EXISTS FOR (n:Drug) REQUIRE n.slug IS UNIQUE",
    "CREATE CONSTRAINT paper_key IF NOT EXISTS FOR (n:Paper) REQUIRE n.key IS UNIQUE",
    "CREATE CONSTRAINT atc_code IF NOT EXISTS FOR (n:AtcCode) REQUIRE n.code IS UNIQUE",
    "CREATE CONSTRAINT qcode_id IF NOT EXISTS FOR (n:QCode) REQUIRE n.parameter_id IS UNIQUE",
    "CREATE CONSTRAINT gene_symbol IF NOT EXISTS FOR (n:Gene) REQUIRE n.symbol IS UNIQUE",
    "CREATE CONSTRAINT model_id IF NOT EXISTS FOR (n:Model) REQUIRE n.model_id IS UNIQUE",
    "CREATE CONSTRAINT g_record_key IF NOT EXISTS FOR (n:Record) REQUIRE n.key IS UNIQUE",
    "CREATE CONSTRAINT g_parameter_key IF NOT EXISTS FOR (n:Parameter) REQUIRE n.key IS UNIQUE",
    "CREATE CONSTRAINT g_chunk_key IF NOT EXISTS FOR (n:Chunk) REQUIRE n.key IS UNIQUE",
    "CREATE CONSTRAINT g_table_key IF NOT EXISTS FOR (n:Table) REQUIRE n.key IS UNIQUE",
    "CREATE CONSTRAINT g_compound_key IF NOT EXISTS FOR (n:Compound) REQUIRE n.key IS UNIQUE",
    "CREATE CONSTRAINT g_claim_key IF NOT EXISTS FOR (n:Claim) REQUIRE n.key IS UNIQUE",
    "CREATE CONSTRAINT g_check_id IF NOT EXISTS FOR (n:Check) REQUIRE n.id IS UNIQUE",
    "CREATE CONSTRAINT g_simulation_id IF NOT EXISTS FOR (n:Simulation) REQUIRE n.model_id IS UNIQUE",
    "CREATE CONSTRAINT g_category_name IF NOT EXISTS FOR (n:Category) REQUIRE n.name IS UNIQUE",
    "CREATE CONSTRAINT g_datasource_name IF NOT EXISTS FOR (n:DataSource) REQUIRE n.name IS UNIQUE",
    "CREATE CONSTRAINT g_figure_key IF NOT EXISTS FOR (n:Figure) REQUIRE n.key IS UNIQUE",
    "CREATE CONSTRAINT g_guideline_id IF NOT EXISTS FOR (n:Guideline) REQUIRE n.id IS UNIQUE",
    "CREATE CONSTRAINT g_annotation_id IF NOT EXISTS FOR (n:ClinicalAnnotation) REQUIRE n.id IS UNIQUE",
    "CREATE CONSTRAINT g_reference_id IF NOT EXISTS FOR (n:Reference) REQUIRE n.id IS UNIQUE",
    "CREATE INDEX g_reference_doi IF NOT EXISTS FOR (n:Reference) ON (n.doi)",
    "CREATE INDEX g_reference_pmid IF NOT EXISTS FOR (n:Reference) ON (n.pmid)",
    "CREATE INDEX g_reference_title IF NOT EXISTS FOR (n:Reference) ON (n.title_norm)",
    "CREATE INDEX paper_title_norm IF NOT EXISTS FOR (n:Paper) ON (n.title_norm)",
    "CREATE INDEX paper_pmid IF NOT EXISTS FOR (n:Paper) ON (n.pmid)",
    "CREATE INDEX paper_doi IF NOT EXISTS FOR (n:Paper) ON (n.doi)",
    "CREATE INDEX g_record_drug IF NOT EXISTS FOR (n:Record) ON (n.drug_slug)",
    "CREATE INDEX g_model_drug IF NOT EXISTS FOR (n:Model) ON (n.drug_slug)",
    "CREATE INDEX g_simulation_drug IF NOT EXISTS FOR (n:Simulation) ON (n.drug_slug)",
    "CREATE INDEX g_claim_drug IF NOT EXISTS FOR (n:Claim) ON (n.drug_slug)",
    "CREATE INDEX g_compound_drug IF NOT EXISTS FOR (n:Compound) ON (n.drug_slug)",
    "CREATE INDEX g_chunk_kind IF NOT EXISTS FOR (n:Chunk) ON (n.kind)",
    "CREATE INDEX paper_stem IF NOT EXISTS FOR (n:Paper) ON (n.stem)",
]

# what the drug owns, deleted before it is written again (always scoped by $slug)
DELETE_OWNED = [
    "MATCH (:Record {drug_slug: $slug})-[:HAS_PARAMETER]->(p:Parameter) DETACH DELETE p",
    "MATCH (r:Record {drug_slug: $slug}) DETACH DELETE r",
    "MATCH (n:Simulation {drug_slug: $slug}) DETACH DELETE n",
    "MATCH (n:Model {drug_slug: $slug}) DETACH DELETE n",
    "MATCH (n:Claim {drug_slug: $slug}) DETACH DELETE n",
    "MATCH (n:Compound {drug_slug: $slug}) DETACH DELETE n",
    "MATCH (:Drug {slug: $slug})-[e:STUDIED_IN|IN_CATEGORY|CLASSIFIED_AS|DESCRIBED_BY]->() DELETE e",
    "MATCH (:Drug {slug: $slug})<-[e:SCREENED|FOR_DRUG]-() DELETE e",
]


def _edge(rel: str, a: tuple[str, str], b: tuple[str, str]) -> str:
    """UNWIND $rows {a, b, props} and connect (a)-[rel]->(b) by key."""
    (la, ka), (lb, kb) = a, b
    return (f"UNWIND $rows AS r MATCH (a:{la} {{{ka}: r.a}}), (b:{lb} {{{kb}: r.b}}) "
            f"CREATE (a)-[e:{rel}]->(b) SET e = r.props")


def statements(g: dict, input_hash_: str) -> list[tuple[str, dict]]:
    """The write, as (cypher, params) in dependency order — run in one transaction."""
    slug = g["slug"]
    out = [(c, {}) for c in DELETE_OWNED]
    add = out.append
    add(("MERGE (d:Drug {slug: $slug}) SET d += $props", {"props": g["drug"]}))
    add(("UNWIND $rows AS r MERGE (a:AtcCode {code: r.code}) SET a += r.props "
         "WITH a, r WHERE r.parent IS NOT NULL MERGE (p:AtcCode {code: r.parent}) "
         "MERGE (a)-[:PART_OF]->(p)", {"rows": g["atc"]}))
    add(("UNWIND $codes AS c MATCH (d:Drug {slug: $slug}), (a:AtcCode {code: c}) "
         "CREATE (d)-[:CLASSIFIED_AS]->(a)", {"codes": g["atc_codes"]}))
    add(("UNWIND $rows AS n MERGE (c:Category {name: n}) WITH c "
         "MATCH (d:Drug {slug: $slug}) CREATE (d)-[:IN_CATEGORY {source: 'drugbank'}]->(c)",
         {"rows": g["categories"]}))
    add((PAPER_MERGE, {"rows": g["papers"]}))
    add(("UNWIND $rows AS r MERGE (t:Table {key: r.key}) SET t += r.props WITH t, r "
         "MATCH (p:Paper {key: r.paper}) MERGE (t)-[:IN_PAPER]->(p)", {"rows": g["tables"]}))
    # SET +=, never =: a chunk keeps the vector --embed gave it while its text is unchanged
    add(("UNWIND $rows AS r MERGE (c:Chunk {key: r.key}) SET c += r.props WITH c, r "
         "MATCH (p:Paper {key: r.paper}) MERGE (c)-[:IN_PAPER]->(p)", {"rows": g["chunks"]}))
    add(("UNWIND $rows AS r MATCH (c:Chunk {key: r.a}), (t:Table {key: r.b}) "
         "MERGE (c)-[:OF_TABLE]->(t)", {"rows": g["chunk_tables"]}))
    add(("UNWIND $rows AS r MERGE (f:Figure {key: r.key}) SET f = r.props WITH f, r "
         "MATCH (p:Paper {key: r.paper}) MERGE (f)-[:IN_PAPER]->(p)", {"rows": g["figures"]}))
    add(("UNWIND $rows AS r MATCH (c:Chunk {key: r.a}), (f:Figure {key: r.b}) "
         "MERGE (c)-[:OF_FIGURE]->(f)", {"rows": g["chunk_figures"]}))
    keep = [r["key"] for r in g["chunks"] + g["tables"] + g["figures"]]
    add(("UNWIND $papers AS k MATCH (p:Paper {key: k})<-[:IN_PAPER]-(x) "
         "WHERE (x:Chunk OR x:Table OR x:Figure) AND NOT x.key IN $keep "
         "AND NOT EXISTS { MATCH (p)<-[:STUDIED_IN]-(o:Drug) WHERE o.slug <> $slug } "
         "DETACH DELETE x", {"papers": sorted({r["key"] for r in g["papers"]}), "keep": keep}))
    # DrugBank passages hang off the drug itself
    add(("UNWIND $rows AS r MERGE (c:Chunk {key: r.key}) SET c += r.props "
         "MERGE (s:DataSource {name: r.source}) MERGE (c)-[:FROM_SOURCE]->(s) WITH c "
         "MATCH (d:Drug {slug: $slug}) MERGE (c)-[:ABOUT]->(d)", {"rows": g["drug_chunks"]}))
    add(("MATCH (c:Chunk)-[:ABOUT]->(:Drug {slug: $slug}) WHERE NOT c.key IN $keep "
         "DETACH DELETE c", {"keep": [r["key"] for r in g["drug_chunks"]]}))
    # ClinPGx guideline and clinical annotations are shared between the drugs they name
    for label, nodes, texts, rel in (("Guideline", "guidelines", "guideline_chunks", "IN_GUIDELINE"),
                                     ("ClinicalAnnotation", "annotations", "annotation_chunks",
                                      "IN_ANNOTATION")):
        add((f"UNWIND $rows AS r MERGE (x:{label} {{id: r.id}}) SET x += r.props WITH x, r "
             "MATCH (d:Drug {slug: $slug}) CREATE (x)-[:FOR_DRUG]->(d) WITH x, r "
             "UNWIND r.genes AS s MERGE (n:Gene {symbol: s}) MERGE (x)-[:FOR_GENE]->(n)",
             {"rows": g[nodes]}))
        add((f"UNWIND $rows AS r MERGE (c:Chunk {{key: r.key}}) SET c += r.props WITH c, r "
             f"MATCH (x:{label} {{id: r.of}}) MERGE (c)-[:{rel}]->(x)", {"rows": g[texts]}))
        add((f"MATCH (:Drug {{slug: $slug}})<-[:FOR_DRUG]-(:{label})<-[:{rel}]-(c:Chunk) "
             "WHERE NOT c.key IN $keep DETACH DELETE c", {"keep": [r["key"] for r in g[texts]]}))
    # citations: the parsed reference lists, then CITES wherever a reference is a paper in the
    # graph — resolved both ways, so the order in which drugs are written does not matter
    add(("UNWIND $papers AS k MATCH (:Drug {slug: $slug})-[:STUDIED_IN]->(:Paper {key: k})"
         "-[e:REFERENCES|CITES]->(x) DELETE e "
         "WITH DISTINCT x WHERE x:Reference AND NOT EXISTS { (x)<-[:REFERENCES]-() } DELETE x",
         {"papers": sorted({r["a"] for r in g["references"]})}))
    add(("UNWIND $rows AS r MATCH (a:Paper {key: r.a}) MERGE (x:Reference {id: r.id}) "
         "SET x += r.props MERGE (a)-[:REFERENCES]->(x)", {"rows": g["references"]}))
    papers = sorted({r["key"] for r in g["papers"]})
    for f, extra in (("doi", ""), ("pmid", ""),
                     # a title stands in for a DOI only where one side has none, and only
                     # within a year of the reference's (online-first vs print)
                     ("title_norm", " AND (x.doi IS NULL OR b.doi IS NULL) AND (x.year IS NULL "
                      "OR b.year IS NULL OR abs(toInteger(x.year) - toInteger(b.year)) <= 1)")):
        by = f.split("_")[0]
        add((f"UNWIND $papers AS k MATCH (a:Paper {{key: k}})-[:REFERENCES]->(x:Reference) "
             f"WHERE x.{f} IS NOT NULL MATCH (b:Paper {{{f}: x.{f}}}) WHERE a <> b{extra} "
             f"MERGE (a)-[e:CITES]->(b) ON CREATE SET e.by = '{by}'", {"papers": papers}))
        add((f"UNWIND $papers AS k MATCH (b:Paper {{key: k}}) WHERE b.{f} IS NOT NULL "
             f"MATCH (x:Reference {{{f}: b.{f}}})<-[:REFERENCES]-(a:Paper) WHERE a <> b{extra} "
             f"MERGE (a)-[e:CITES]->(b) ON CREATE SET e.by = '{by}'", {"papers": papers}))
    add(("UNWIND $rows AS r MERGE (s:DataSource {name: r.b})", {"rows": g["based_on"]}))
    add(("UNWIND $rows AS r CREATE (c:Claim) SET c = r.props WITH c "
         "MATCH (d:Drug {slug: $slug}) CREATE (d)-[:DESCRIBED_BY]->(c)", {"rows": g["claims"]}))
    add((_edge("BASED_ON", ("Claim", "key"), ("DataSource", "name")), {"rows": g["based_on"]}))
    add((_edge("CITES_TEXT", ("Claim", "key"), ("Chunk", "key")), {"rows": g["claim_text"]}))
    add(("UNWIND $rows AS r CREATE (c:Compound) SET c = r.props WITH c "
         "MATCH (d:Drug {slug: $slug}) CREATE (d)-[:HAS_COMPOUND]->(c)", {"rows": g["compounds"]}))
    add(("UNWIND $rows AS r MERGE (q:QCode {parameter_id: r.parameter_id}) SET q += r.props",
         {"rows": g["qcodes"]}))
    add(("UNWIND $rows AS s MERGE (:Gene {symbol: s})", {"rows": g["genes"]}))
    for label in ("PK", "PD", "PGx"):
        rows = [r for r in g["records"] if r["label"] == label]
        add((f"UNWIND $rows AS r CREATE (x:Record:{label}) SET x = r.props", {"rows": rows}))
    rec_edges = [{"a": r["key"], "b": r["paper"], "props": {}} for r in g["records"]]
    add((_edge("FROM_PAPER", ("Record", "key"), ("Paper", "key")), {"rows": rec_edges}))
    add(("UNWIND $rows AS r MATCH (x:Record {key: r.key}), (d:Drug {slug: $slug}) "
         "CREATE (x)-[:OF_DRUG]->(d)", {"rows": g["records"]}))
    add((_edge("MEASURES", ("Record", "key"), ("Compound", "key")), {"rows": g["measures"]}))
    add(("UNWIND $rows AS r MATCH (a:Record {key: r.a}) MERGE (b:Check {id: r.b}) "
         "CREATE (a)-[e:CHECKED]->(b) SET e = r.props", {"rows": g["checks"]}))
    add((_edge("FOR_GENE", ("Record", "key"), ("Gene", "symbol")), {"rows": g["for_gene"]}))
    add((_edge("MODIFIES", ("Record", "key"), ("QCode", "parameter_id")), {"rows": g["modifies"]}))
    add((_edge("DRIVEN_BY", ("Record", "key"), ("Record", "key")), {"rows": g["driven_by"]}))
    add((_edge("DRIVEN_BY_PAPER", ("Record", "key"), ("Paper", "key")),
         {"rows": g["driven_by_paper"]}))
    add(("UNWIND $rows AS r MERGE (m:Model {model_id: r.props.model_id}) SET m += r.props",
         {"rows": g["models"]}))
    add((_edge("EMITTED_AS", ("Record", "key"), ("Model", "model_id")), {"rows": g["emitted_as"]}))
    add(("UNWIND $rows AS r MERGE (s:Simulation {model_id: r.model}) SET s += r.props WITH s, r "
         "MATCH (m:Model {model_id: r.model}) MERGE (m)-[:SIMULATED_AS]->(s)",
         {"rows": g["simulations"]}))
    add(("UNWIND $rows AS r CREATE (p:Parameter) SET p = r.props WITH p, r "
         "MATCH (x:Record {key: r.record}) CREATE (x)-[:HAS_PARAMETER]->(p)",
         {"rows": g["parameters"]}))
    is_a = [{"a": p["key"], "b": p["props"]["parameter_id"], "props": {}}
            for p in g["parameters"] if p["props"].get("parameter_id")]
    add((_edge("IS_A", ("Parameter", "key"), ("QCode", "parameter_id")), {"rows": is_a}))
    add((_edge("OF_COMPOUND", ("Parameter", "key"), ("Compound", "key")),
         {"rows": g["of_compound"]}))
    add((_edge("REPORTED_IN", ("Parameter", "key"), ("Paper", "key")), {"rows": g["reported_in"]}))
    for target in ("Table", "Chunk", "Paper"):
        rows = [e for e in g["evidence"] if e["target"] == target]
        add((_edge("SUPPORTED_BY", ("Parameter", "key"), (target, "key")), {"rows": rows}))
    add((_edge("SCREENED", ("Paper", "key"), ("Drug", "slug")), {"rows": g["screened"]}))
    add(("MATCH (d:Drug {slug: $slug}) SET d.graph_input_hash = $h, d.graph_loader_version = $v, "
         "d.graph_synced_at = $at, d.graph_counts = $counts",
         {"h": input_hash_, "v": LOADER_VERSION, "at": datetime.now(timezone.utc).isoformat(
             timespec="seconds"), "counts": json.dumps(g["counts"], sort_keys=True)}))
    return [(c, {"slug": slug, **p}) for c, p in out]


# ── connection ────────────────────────────────────────────────────────────────

def config() -> dict | None:
    """The graph connection, or None when no graph is configured (every hook is then a no-op)."""
    try:
        local = json.loads(paths.LOCAL_CONFIG.read_text(encoding="utf-8")).get("graph") or {}
    except (OSError, ValueError, AttributeError):
        local = {}
    uri = os.environ.get("PK_GRAPH_URI") or local.get("uri")
    if not uri:
        return None
    password = os.environ.get("PK_GRAPH_PASSWORD")
    if not password:
        f = Path(os.environ.get("PK_GRAPH_PASSWORD_FILE") or local.get("password_file")
                 or PASSWORD_FILE).expanduser()
        password = f.read_text(encoding="utf-8").strip() if f.is_file() else ""
    return {"uri": uri, "user": os.environ.get("PK_GRAPH_USER") or local.get("user") or "neo4j",
            "password": password,
            "database": os.environ.get("PK_GRAPH_DATABASE") or local.get("database") or "neo4j"}


_DRIVER = None
_SCHEMA_DONE = False
_UNREACHABLE: str | None = None     # set once a hook found the graph down; later hooks skip
_OUTSIDE_REPORTED: list = []        # the hooks name an outside-KB run once, not per drug


def _driver(cfg: dict):
    global _DRIVER
    if _DRIVER is None:
        from neo4j import GraphDatabase
        drv = GraphDatabase.driver(cfg["uri"], auth=(cfg["user"], cfg["password"]),
                                   connection_timeout=5, notifications_min_severity="OFF")
        drv.verify_connectivity()
        _DRIVER = drv
    return _DRIVER


def _ensure_schema(drv, database: str) -> None:
    global _SCHEMA_DONE
    if not _SCHEMA_DONE:
        for stmt in SCHEMA:                 # schema changes cannot share a transaction with data
            drv.execute_query(stmt, database_=database)
        _SCHEMA_DONE = True


def stored_hash(drv, database: str, slug: str) -> str | None:
    rec = drv.execute_query("MATCH (d:Drug {slug: $s}) RETURN d.graph_input_hash AS h",
                            s=slug, database_=database).records
    return rec[0]["h"] if rec else None


def _drug_dir(drug) -> Path:
    d = Path(drug) if isinstance(drug, Path) else paths.find_drug_dir(str(drug))
    if d is None or not Path(d).is_dir():
        raise FileNotFoundError(f"no drug directory for {drug!r}")
    return Path(d).resolve()


def graph_kb_root() -> Path:
    """The knowledge base the graph mirrors: PK_GRAPH_KB_ROOT, else `"graph": {"kb_root": …}`
    in pharmacolibrary.local.json, else the machine's own KB (paths.configured_kb_root) —
    never PHARMACOLIB_KB_ROOT, which benchmark overlays and regression runs point elsewhere."""
    env = os.environ.get("PK_GRAPH_KB_ROOT")
    if env:
        return Path(env).expanduser()
    try:
        local = json.loads(paths.LOCAL_CONFIG.read_text(encoding="utf-8")).get("graph") or {}
    except (OSError, ValueError, AttributeError):
        local = {}
    if isinstance(local.get("kb_root"), str) and local["kb_root"].strip():
        return Path(local["kb_root"]).expanduser()
    return paths.configured_kb_root()


def in_graph_kb(d) -> bool:
    """Whether drug folder `d` belongs to the KB the graph mirrors. A drug's key is its folder
    name, so an overlay's drug_allopurinol would replace the real one. drugs/, drugs_non_atc/
    and toxins/ may be symlinks to another disk: both the written and the resolved paths count."""
    root = graph_kb_root()
    bases = set()
    for b in (root, root / "drugs", root / "drugs_non_atc", root / "toxins"):
        bases.add(Path(os.path.abspath(b)))
        try:
            bases.add(b.resolve())
        except OSError:
            pass
    d = Path(d)
    cands = {Path(os.path.abspath(d)), d.resolve()}
    return any(c == b or b in c.parents for c in cands for b in bases)


class OutsideGraphKB(RuntimeError):
    """A drug folder of another KB (an overlay, a regression fixture) must not be synced."""


def sync_drug(drug, *, force: bool = False, cfg: dict | None = None) -> dict:
    """Bring one drug's subgraph in line with its files. Idempotent; skips an unchanged drug.
    Refuses a drug folder outside the KB the graph mirrors (graph_kb_root)."""
    d = _drug_dir(drug)
    if not in_graph_kb(d):
        raise OutsideGraphKB(f"{d} is not in the knowledge base the graph mirrors "
                             f"({graph_kb_root()}); PK_GRAPH_KB_ROOT selects another")
    cfg = cfg or config()
    if cfg is None:
        raise RuntimeError("no graph configured — set PK_GRAPH_URI (see export/graph_sync.py)")
    h = input_hash(d)
    drv = _driver(cfg)
    _ensure_schema(drv, cfg["database"])
    if not force and stored_hash(drv, cfg["database"], d.name) == h:
        return {"drug": d.name, "action": "unchanged", "hash": h}
    t0 = time.perf_counter()
    g = collect(d)
    stmts = statements(g, h)

    def work(tx):
        for cypher, params in stmts:
            if "$rows" in cypher and not params.get("rows"):
                continue
            tx.run(cypher, params).consume()

    with drv.session(database=cfg["database"]) as s:
        s.execute_write(work)
    return {"drug": d.name, "action": "written", "hash": h, "counts": g["counts"],
            "evidence": summarize(g), "seconds": round(time.perf_counter() - t0, 1)}


def sync_drug_safe(drug, **kw) -> dict | None:
    """sync_drug for the agents' hooks: never raises, silent when no graph is configured or
    PK_GRAPH_SYNC=0. A graph that cannot be reached is reported once per process and skipped
    after that, so a long engineer run with Neo4j down does not wait on every drug."""
    global _UNREACHABLE
    if os.environ.get("PK_GRAPH_SYNC", "1").strip().lower() in ("0", "false", "no", "off"):
        return None
    cfg = config()
    if cfg is None or _UNREACHABLE:
        return None
    try:
        r = sync_drug(drug, cfg=cfg, **kw)
    except OutsideGraphKB as e:
        # a benchmark overlay or regression run: its drugs are not the graph's
        if not _OUTSIDE_REPORTED:
            print(f"[graph_sync] not synced: {e} (reported once per run)", flush=True)
            _OUTSIDE_REPORTED.append(True)
        return None
    except Exception as e:                                       # noqa: BLE001
        down = isinstance(e, (ImportError, OSError)) or type(e).__name__ in (
            "ServiceUnavailable", "AuthError", "SessionExpired", "ConfigurationError")
        if down:
            _UNREACHABLE = f"{type(e).__name__}: {e}"
        print(f"[graph_sync] {drug}: graph not updated ({type(e).__name__}: {e})"
              + ("; skipping the graph for the rest of this run" if down else "")
              + f" — `python -m pharmacolib.export.graph_sync --drug {drug}` catches up",
              flush=True)
        return None
    if r["action"] == "unchanged":
        print(f"[graph_sync] {r['drug']}: unchanged", flush=True)
    else:
        c, e = r["counts"], r["evidence"]
        print(f"[graph_sync] {r['drug']}: {c['records']} records, {c['parameters']} parameters, "
              f"{c['evidence']} evidence links, {c['chunks']} chunks, {c['papers']} papers "
              f"({r['seconds']} s); {e['params_from_non_estimate_column']} value(s) from a "
              f"non-estimate column, {e['prose_verified']}/{e['prose_edges']} prose values found",
              flush=True)
    return r


# ── maintenance: embed, gc, check ─────────────────────────────────────────────

# embedding transports: an Ollama host, or an OpenAI-compatible provider of pk.agent (einfracz)
EMBED_BACKENDS = ("ollama", "einfracz", "openai")
EMBED_DEFAULT_MODEL = {"einfracz": "qwen3-embedding-4b"}
# Qwen3 embedding models embed a query with an instruction and a passage without one
QUERY_INSTRUCTION = {"qwen3-embedding": "Instruct: Given a question about a drug's "
                     "pharmacokinetics, pharmacodynamics or pharmacogenetics, retrieve passages "
                     "of papers, drug monographs or pharmacogenetic guidelines that answer "
                     "it\nQuery: "}


def embed_model(backend: str, model: str | None = None) -> str:
    if model:
        return model
    if backend == "ollama":
        from pharmacolib.rag import common
        return common.DEFAULT_EMBED_MODEL
    return (os.environ.get(f"{backend.upper()}_EMBED_MODEL")
            or EMBED_DEFAULT_MODEL.get(backend) or "text-embedding-3-small")


def embedder(backend: str, model: str, host: str | None = None):
    """texts -> vectors. Ollama needs `host`; an OpenAI-compatible provider takes its URL and
    key from pk.agent (EINFRACZ_API_KEY, or the key file EINFRACZ_API_KEY_FILE names) and
    waits out its rate limit."""
    if backend == "ollama":
        if not host:
            raise SystemExit("[graph_sync] the ollama backend needs --host")
        from pharmacolib.rag import common
        return lambda texts: common.embed_texts(texts, model=model, ollama_url=host)
    from openai import OpenAI
    from pharmacolib.pk.agent import (_connection_retry, _rate_limit_retry,
                                               openai_provider)
    url, key = openai_provider(backend)
    client = OpenAI(base_url=url, api_key=key, timeout=180, max_retries=2)

    def run(texts):
        # a lost network or a timed-out call is waited out like the chat calls' (an 8-hour
        # embedding run died on one APITimeoutError); a 429 or 502/503 is waited out inside
        label = f"embed {model}"
        once = lambda: client.embeddings.create(model=model, input=texts)  # noqa: E731
        resp = _connection_retry(lambda: _rate_limit_retry(once, label), label, url)
        return [d.embedding for d in sorted(resp.data, key=lambda d: d.index)]
    return run


def _query_text(model: str, text: str) -> str:
    prefix = next((p for k, p in QUERY_INSTRUCTION.items() if k in model.lower()), "")
    return prefix + text


def _vector_index(drv, db: str, dim: int) -> None:
    """The chunk vector index at `dim`. A different model's index is rebuilt: Neo4j does not
    index a vector of another dimension, it skips it silently."""
    rows = drv.execute_query("SHOW VECTOR INDEXES YIELD name, options WHERE name = "
                             "'g_chunk_embedding' RETURN options", database_=db).records
    have = (rows[0]["options"].get("indexConfig") or {}).get("vector.dimensions") if rows else None
    if have == dim:
        return
    if rows:
        drv.execute_query("DROP INDEX g_chunk_embedding", database_=db)
    drv.execute_query(
        "CREATE VECTOR INDEX g_chunk_embedding IF NOT EXISTS FOR (c:Chunk) ON (c.embedding) "
        "OPTIONS {indexConfig: {`vector.dimensions`: $dim, "
        "`vector.similarity_function`: 'cosine'}}", dim=dim, database_=db)


# the drugs a chunk is about: those studying its paper, its DrugBank drug, the drugs a
# ClinPGx annotation names (a Cypher expression over `c`)
CHUNK_DRUGS = ("COLLECT { MATCH (c)-[:IN_PAPER]->(:Paper)<-[:STUDIED_IN]-(d:Drug) RETURN d.slug AS s "
               "UNION MATCH (c)-[:ABOUT]->(d:Drug) RETURN d.slug AS s "
               "UNION MATCH (c)-[:IN_GUIDELINE|IN_ANNOTATION]->()-[:FOR_DRUG]->(d:Drug) "
               "RETURN d.slug AS s }")


EMBED_PAGE = 1024   # candidate chunks read per selection query
# which passages --embed sends: every one, or those that carry a paper's findings — the
# abstract, the results, tables, and any passage a parameter's value was found in
EMBED_SCOPES = {"all": None,
                "evidence": "(c.section_type IN ['abstract', 'results', 'table'] "
                            "OR EXISTS { (c)<-[:SUPPORTED_BY]-(:Parameter) })"}


def _embed_progress(done: int, total: int, elapsed: float) -> str:
    """'embedded 1280/369760 chunk(s) (0.3 %, 86 s, 14.9/s, ETA 6h52m)'. `total` was counted
    at the start; chunks a concurrent sync adds later are not in it, so done can pass it."""
    rate = done / elapsed if elapsed > 0 else 0.0
    pct = f"{100 * done / total:.1f} %, " if total else ""
    eta = ""
    if rate and total > done:
        m = round((total - done) / rate / 60)
        eta = f", ETA {m // 60}h{m % 60:02d}m"
    return (f"embedded {done}/{total} chunk(s) ({pct}{elapsed:.0f} s, {rate:.1f}/s{eta})")


def embed(cfg: dict, *, model: str, backend: str = DEFAULT_BACKEND, host: str | None = None,
          batch: int = 32, limit: int = 0, open_only: bool = False,
          drug: str | None = None, drugs: list[str] | None = None, scope: str = "all") -> dict:
    """Write chunk vectors. Separate from the sync on purpose: the agents' hook makes no model
    calls. Only chunks without a vector from `model` are sent; `open_only` sends only openly
    licensed text, `drug` / `drugs` only those drugs' passages (their papers, DrugBank,
    ClinPGx), `scope` which passages (EMBED_SCOPES)."""
    run = embedder(backend, model, host)
    drv = _driver(cfg)
    db = cfg["database"]
    slugs = ([drug] if drug else []) + list(drugs or [])
    match = "MATCH (c:Chunk)"
    where = ("(c.embedding IS NULL OR c.embed_model IS NULL OR c.embed_model <> $model)"
             + (" AND c.open_text = true" if open_only else "")
             + (f" AND {EMBED_SCOPES[scope]}" if EMBED_SCOPES[scope] else "")
             + (f" AND any(s IN {CHUNK_DRUGS} WHERE s IN $slugs)" if slugs else ""))
    done, dim, t0 = 0, None, time.perf_counter()
    # the selection costs the same for 32 rows as for a thousand (it scans every chunk), so it
    # reads a page of candidates and embeds them `batch` at a time, each batch written at once
    page = max(batch, EMBED_PAGE)
    # counted once, for the progress line: what this run still has to send
    total = drv.execute_query(f"{match} WHERE {where} RETURN count(DISTINCT c) AS n",
                              model=model, slugs=slugs, database_=db).records[0]["n"]
    if limit:
        total = min(total, limit)
    print(f"[graph_sync] {total} chunk(s) to embed with {model}", flush=True)
    while not limit or done < limit:
        n = min(page, limit - done) if limit else page
        rows = drv.execute_query(f"{match} WHERE {where} WITH DISTINCT c "
                                 f"RETURN c.key AS key, c.text AS text ORDER BY c.key LIMIT $n",
                                 model=model, n=n, slugs=slugs, database_=db).records
        if not rows:
            break
        for i in range(0, len(rows), batch):
            part = rows[i:i + batch]
            vecs = run([r["text"] for r in part])
            if len(vecs) != len(part):
                raise SystemExit(f"[graph_sync] {backend} returned {len(vecs)} vectors for "
                                 f"{len(part)} texts")
            if dim is None:
                dim = len(vecs[0])
                _vector_index(drv, db, dim)
            # setNodeVectorProperty stores float32 (SET stores float64, twice the size); the
            # VECTOR type would too, but the community edition's aligned store refuses it
            drv.execute_query("UNWIND $rows AS r MATCH (c:Chunk {key: r.key}) "
                              "CALL db.create.setNodeVectorProperty(c, 'embedding', r.v) "
                              "SET c.embed_model = $model",
                              rows=[{"key": r["key"], "v": [float(x) for x in v]}
                                    for r, v in zip(part, vecs)], model=model, database_=db)
            done += len(part)
            print(f"[graph_sync] {_embed_progress(done, total, time.perf_counter() - t0)}",
                  flush=True)
    return {"embedded": done, "dim": dim, "model": model, "backend": backend}


def search(cfg: dict, text: str, *, backend: str, model: str | None = None,
           host: str | None = None, k: int = 10, drug: str | None = None) -> list[dict]:
    """The passages nearest a question, with what the graph knows about each: its paper (or
    DrugBank / ClinPGx source), the drugs it concerns, and the parameters whose evidence it is.
    `model` defaults to the one most chunks were embedded with."""
    drv = _driver(cfg)
    db = cfg["database"]
    if not model:
        rec = drv.execute_query("MATCH (c:Chunk) WHERE c.embed_model IS NOT NULL "
                                "RETURN c.embed_model AS m, count(*) AS n ORDER BY n DESC LIMIT 1",
                                database_=db).records
        if not rec:
            raise SystemExit("[graph_sync] no chunk has a vector yet — run --embed first")
        model = rec[0]["m"]
    vec = embedder(backend, model, host)([_query_text(model, text)])[0]
    # ask the index for more than k: hits of another model, or another drug, are dropped
    rows = drv.execute_query(
        "CALL db.index.vector.queryNodes('g_chunk_embedding', $n, $v) YIELD node AS c, score "
        "WHERE c.embed_model = $model "
        f"WITH c, score, {CHUNK_DRUGS} AS drugs WHERE $slug IS NULL OR $slug IN drugs "
        "OPTIONAL MATCH (c)-[:IN_PAPER]->(p:Paper) "
        "OPTIONAL MATCH (c)<-[:SUPPORTED_BY]-(q:Parameter) "
        "RETURN score, c.kind AS kind, c.section_type AS section, c.text AS text, "
        "c.open_text AS open_text, p.stem AS stem, coalesce(p.title, c.title) AS title, "
        "p.year AS year, p.key AS paper, c.source AS source, c.url AS url, drugs, "
        "collect(DISTINCT q.name + ' = ' + coalesce(q.value, '?')) AS supports "
        "ORDER BY score DESC LIMIT $k",
        n=max(k * 10, 50), v=[float(x) for x in vec], model=model, k=k, slug=drug,
        database_=db).records
    return [r.data() for r in rows]


def gc(cfg: dict) -> dict[str, int]:
    """Remove what nothing links to any more: papers (with their chunks, tables and figures),
    ClinPGx annotations no drug names, DrugBank passages of a removed drug, and references
    no paper lists."""
    drv = _driver(cfg)
    out = {}
    for what, q in (
            ("papers", "MATCH (p:Paper) WHERE NOT (p)<-[:STUDIED_IN|FROM_PAPER|SUPPORTED_BY|"
                       "DRIVEN_BY_PAPER|REPORTED_IN]-() AND NOT (p)-[:SCREENED]->() "
                       "OPTIONAL MATCH (p)<-[:IN_PAPER]-(x) DETACH DELETE x, p "
                       "RETURN count(DISTINCT p) AS n"),
            ("annotations", "MATCH (a) WHERE (a:Guideline OR a:ClinicalAnnotation) "
                            "AND NOT (a)-[:FOR_DRUG]->() OPTIONAL MATCH (a)<-[:IN_GUIDELINE|"
                            "IN_ANNOTATION]-(c) DETACH DELETE c, a RETURN count(DISTINCT a) AS n"),
            ("drugbank passages", "MATCH (c:Chunk {kind: 'drugbank'}) WHERE NOT (c)-[:ABOUT]->() "
                                  "DETACH DELETE c RETURN count(c) AS n"),
            ("references", "MATCH (x:Reference) WHERE NOT (x)<-[:REFERENCES]-() "
                           "DELETE x RETURN count(x) AS n")):
        rec = drv.execute_query(q, database_=cfg["database"]).records
        out[what] = rec[0]["n"] if rec else 0
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug", help="sync this drug")
    ap.add_argument("--source", help="sync every changed drug of a set (dbs, ddd, atc, dg-* …)")
    ap.add_argument("--force", action="store_true", help="write even when the inputs are unchanged")
    ap.add_argument("--dry-run", action="store_true",
                    help="read the files and print what would be written; no database")
    ap.add_argument("--check", action="store_true", help="report stale drugs; write nothing")
    ap.add_argument("--embed", action="store_true",
                    help="write chunk vectors (--drug limits it to that drug's passages)")
    ap.add_argument("--search", metavar="TEXT", help="the passages nearest TEXT (--drug filters)")
    ap.add_argument("--k", type=int, default=10, help="--search: how many passages")
    ap.add_argument("--backend", choices=EMBED_BACKENDS,
                    default=os.environ.get("PK_GRAPH_EMBED_BACKEND") or DEFAULT_BACKEND,
                    help="embedding transport: an Ollama --host, or an OpenAI-compatible "
                         "provider of pk.agent (einfracz: e-INFRA CZ)")
    ap.add_argument("--host", help="Ollama host for --embed (not one running a benchmark)")
    ap.add_argument("--model", default=None,
                    help="embedding model (default: rag.common's for ollama, "
                         "qwen3-embedding-4b for einfracz; --search: the stored one)")
    ap.add_argument("--batch", type=int, default=32)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--open-only", action="store_true", help="--embed only openly licensed text")
    ap.add_argument("--scope", choices=sorted(EMBED_SCOPES), default="all",
                    help="--embed which passages: all, or evidence (abstract, results, tables "
                         "and passages a parameter's value was found in)")
    ap.add_argument("--gc", action="store_true",
                    help="remove papers, annotations, DrugBank passages and references nothing links to")
    args = ap.parse_args()

    dirs = []
    if args.drug:
        dirs = [_drug_dir(args.drug)]
    elif args.source:
        dirs = sorted({d.resolve() for d in paths.resolve_source_dirs(args.source)
                       if d is not None and d.is_dir()}, key=lambda p: p.name)

    if args.dry_run:
        for d in dirs:
            g = collect(d)
            print(f"[graph_sync] {d.name}: " + "  ".join(
                f"{k}={v}" for k, v in sorted(g["counts"].items()) if v))
            print(f"[graph_sync] {d.name} evidence: {json.dumps(summarize(g))}")
        return 0

    cfg = config()
    if cfg is None:
        raise SystemExit("[graph_sync] no graph configured — set PK_GRAPH_URI "
                         "(e.g. bolt://localhost:7688) or 'graph' in pharmacolibrary.local.json")
    slug = dirs[0].name if args.drug and dirs else None
    if args.embed:
        print(embed(cfg, model=embed_model(args.backend, args.model), backend=args.backend,
                    host=args.host, batch=args.batch, limit=args.limit,
                    open_only=args.open_only, scope=args.scope,
                    drugs=[d.name for d in dirs] if args.source else None, drug=slug))
        return 0
    if args.search:
        for i, r in enumerate(search(cfg, args.search, backend=args.backend, model=args.model,
                                     host=args.host, k=args.k, drug=slug), 1):
            where = f"{r['stem']} ({r['year']})" if r["stem"] else r["source"]
            print(f"{i:2d}. {r['score']:.3f}  {where} [{r['kind']}/{r['section']}]"
                  f"  {', '.join(r['drugs'])}")
            print(f"    {' '.join(str(r['text']).split())[:300]}")
            if r["supports"]:
                print(f"    supports: {'; '.join(r['supports'][:6])}")
        return 0
    if args.gc:
        print("[graph_sync] gc: removed " + ", ".join(f"{n} {k}" for k, n in gc(cfg).items()))
        return 0
    if not dirs:
        ap.error("give --drug or --source")
    if args.check:
        drv = _driver(cfg)
        for d in dirs:
            h, s = input_hash(d), stored_hash(drv, cfg["database"], d.name)
            print(f"{d.name:40s} {'up to date' if s == h else 'missing' if s is None else 'stale'}")
        return 0
    errors = 0
    for d in dirs:
        try:
            r = sync_drug(d, force=args.force, cfg=cfg)
        except Exception as e:                                   # noqa: BLE001
            errors += 1
            print(f"[graph_sync] {d.name}: FAILED ({type(e).__name__}: {e})", flush=True)
            continue
        if r["action"] == "unchanged":
            print(f"[graph_sync] {d.name}: unchanged")
        else:
            print(f"[graph_sync] {d.name}: written in {r['seconds']} s — "
                  + "  ".join(f"{k}={v}" for k, v in sorted(r["counts"].items()) if v))
            print(f"[graph_sync] {d.name} evidence: {json.dumps(r['evidence'])}")
    return 1 if errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
