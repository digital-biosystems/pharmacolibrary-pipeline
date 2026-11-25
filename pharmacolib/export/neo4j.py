#!/usr/bin/env python3
"""
export/neo4j.py — the extracted knowledge as a Neo4j graph, loaded from the SQLite export.

WHY FROM kb.sqlite AND NOT FROM THE YAML

The previous loader walked knowledgebase/ and shipped only the source-database layer
(manifest, DrugBank prose, EMA records, guideline ids, PubMed hits). Nothing the pipeline
actually extracts — the popPK records, their parameters, the PD and PGx records — reached
the graph. export/sqlite.py already normalises exactly those into seven tables with their
provenance intact, and it is what the docs site, the demo and the scorers read. Loading the
graph from that file means the graph can never disagree with them: one export, two shapes.

SQLite stays canonical. The graph is a derived view for the questions SQL answers badly:
variable-depth ones (ATC ancestry, PD models driven by PK models driven by other papers,
values borrowed across papers) and the ones people want to *look at* in Neo4j Browser.

GRAPH SCHEMA

    (:Drug {slug, generic_name, is_toxin})
    (:AtcCode {code, name, level, ddd, ddd_unit, admin_route})        WHO ATC-DDD, all levels
    (:Paper {key, stem, title, year, doi, pmid, journal, license, oa_status})   key = doi, else slug/stem
    (:Record:PK|:PD|:PGx {id, domain, scenario, population, ...})      one label per domain
    (:Parameter {pid, name, value, value_si, unit_si, ..., link_method, rse_percent})
    (:QCode {parameter_id, name, category, units})                     the parameter ontology
    (:Gene {symbol})
    (:Model {model_id})                                                the emitted Modelica/FMU

    (Drug)-[:CLASSIFIED_AS]->(AtcCode)          (AtcCode)-[:PART_OF]->(AtcCode)
    (Drug)-[:STUDIED_IN]->(Paper)
    (Record)-[:OF_DRUG]->(Drug)                 (Record)-[:FROM_PAPER]->(Paper)
    (Record)-[:HAS_PARAMETER]->(Parameter)      (Parameter)-[:IS_A]->(QCode)
    (Parameter)-[:REPORTED_IN {borrowed}]->(Paper)   origin_stem; borrowed when != record's paper
    (Record:PD)-[:DRIVEN_BY {kind}]->(Record:PK)     driver_pk_stem resolved to a PK record
    (Record:PD)-[:DRIVEN_BY_PAPER {kind}]->(Paper)   ... or only to the paper, when it did not
    (Record:PGx)-[:FOR_GENE]->(Gene)            (Record:PGx)-[:MODIFIES]->(QCode)
    (Record)-[:EMITTED_AS]->(Model)

Every write is a MERGE on a key, so the load is idempotent; --clean wipes first so records
that left the export also leave the graph. Rows go in with UNWIND in batches — 23k
parameters one MERGE at a time is minutes, batched it is seconds.

export/graph_sync.py builds a different graph — per drug, from the drug folders, with each
value's evidence (cell, passage, paper) and the paper text — and keys its Record and
Parameter nodes differently. Load the two into different databases, never into one.

    python -m pharmacolib.export.neo4j --dry-run                 # counts only
    python -m pharmacolib.export.neo4j --password ... --clean     # full reload
    python -m pharmacolib.export.neo4j --drug tolvaptan --password ...
    NEO4J_PASSWORD=... python -m pharmacolib.export.neo4j --schema-only
"""
from __future__ import annotations

import argparse
import csv
import os
import sqlite3
import sys
import time
from pathlib import Path

from pharmacolib import paths

DEFAULT_DB = paths.REPO_ROOT / "data" / "rag" / "kb.sqlite"
ATC_CSV_DIR = paths.INPUTS / "atc_codes" / "output"
BATCH = 1000


# ── inputs ────────────────────────────────────────────────────────────────────

def _atc_level(code: str) -> int:
    return {1: 1, 3: 2, 4: 3, 5: 4, 7: 5}.get(len(code), 0)


def _atc_parent(code: str) -> str | None:
    return {1: None, 3: code[0], 4: code[:3], 5: code[:4], 7: code[:5]}.get(len(code))


def load_atc(csv_dir: Path) -> dict[str, dict]:
    """The newest WHO ATC-DDD csv as {code: {code, name, level, ddd, ddd_unit, admin_route, parent}}."""
    files = sorted(csv_dir.glob("*.csv"))
    if not files:
        print(f"[neo4j] no ATC csv in {csv_dir} — ATC hierarchy skipped")
        return {}
    atc: dict[str, dict] = {}
    with open(files[-1], encoding="utf-8") as f:
        for row in csv.DictReader(f):
            code, name = (row.get("atc_code") or "").strip(), (row.get("atc_name") or "").strip()
            if not code or not name or not _atc_level(code):
                continue
            e = atc.setdefault(code, {"code": code, "name": name, "level": _atc_level(code),
                                      "ddd": None, "ddd_unit": None, "admin_route": None,
                                      "parent": _atc_parent(code)})
            if e["ddd"] is None and row.get("ddd"):
                try:
                    e["ddd"] = float(row["ddd"])
                    e["ddd_unit"] = row.get("uom") or None
                    e["admin_route"] = row.get("adm_r") or None
                except ValueError:
                    pass
    print(f"[neo4j] ATC: {files[-1].name}, {len(atc)} codes")
    return atc


def paper_key(drug_slug: str, stem: str, doi: str | None) -> str:
    """One Paper node per publication: the DOI when the export has it (the same paper
    under two drugs then merges), else the per-drug stem — the best key available."""
    return doi.strip().lower() if doi and doi.strip() else f"{drug_slug}/{stem}"


def read_kb(db: Path, *, drug: str | None = None) -> dict[str, list[dict]]:
    """Every table of the SQLite export as row dicts, optionally restricted to one drug,
    with the graph keys (paper key, parameter pid, record labels) computed here so the
    Cypher below is a plain MERGE per row."""
    if not db.is_file():
        raise SystemExit(f"[neo4j] {db} missing — build it with:\n"
                         f"    python -m pharmacolib.export.sqlite --out {db}")
    conn = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    slug = None
    if drug:
        # Accept a slug, a generic name, or the CLI's usual bare name (find_drug_dir's rule).
        row = conn.execute(
            "SELECT slug FROM drug WHERE slug IN (?, ?, ?) OR lower(generic_name) = lower(?)",
            (drug, f"drug_{drug}", f"toxin_{drug}", drug)).fetchone()
        if not row:
            raise SystemExit(f"[neo4j] {drug!r} is not in {db}")
        slug = row[0]
    w = "WHERE drug_slug = ?" if slug else ""
    a = (slug,) if slug else ()

    drugs = [dict(r) for r in conn.execute(
        f"SELECT * FROM drug {w.replace('drug_slug', 'slug')} ORDER BY slug", a)]
    for d in drugs:
        d["atc_codes"] = [c for c in (d["atc_codes"] or "").split(",") if c]
        d["is_toxin"] = bool(d["is_toxin"])

    papers = [dict(r) for r in conn.execute(f"SELECT * FROM paper {w} ORDER BY drug_slug, stem", a)]
    doi_of: dict[tuple[str, str], str | None] = {}
    for p in papers:
        doi_of[(p["drug_slug"], p["stem"])] = p["doi"]
        p["key"] = paper_key(p["drug_slug"], p["stem"], p["doi"])

    # Papers referenced by a record, a borrowed value or a PD driver but absent from the
    # paper table (the export only lists papers with metadata) still get a node, keyed by
    # stem — a record whose paper is missing would otherwise drop out of the MATCH chain
    # and lose every edge after it.
    extra_papers: dict[str, dict] = {}

    def ensure_paper(drug_slug: str, stem: str) -> str:
        key = paper_key(drug_slug, stem, doi_of.get((drug_slug, stem)))
        if (drug_slug, stem) not in doi_of and key not in extra_papers:
            extra_papers[key] = {"key": key, "drug_slug": drug_slug, "stem": stem, "title": None,
                                 "year": None, "doi": None, "pmid": None, "journal": None,
                                 "license": None, "oa_status": None}
        return key

    records = [dict(r) for r in conn.execute(f"SELECT * FROM record {w} ORDER BY id", a)]
    rec_by_id = {r["id"]: r for r in records}
    pk_by_stem: dict[tuple[str, str], int] = {}
    for r in records:
        r["paper_key"] = ensure_paper(r["drug_slug"], r["stem"])
        r["label"] = {"pk": "PK", "pd": "PD", "pgx": "PGx"}.get(r["domain"], "Other")
        if r["domain"] == "pk":
            pk_by_stem.setdefault((r["drug_slug"], r["stem"]), r["id"])

    params = []
    for r in conn.execute(
            f"SELECT p.rowid AS pid, p.* FROM parameter p JOIN record r ON r.id = p.record_id "
            f"{w.replace('drug_slug', 'r.drug_slug')} ORDER BY p.rowid", a):
        d = dict(r)
        rec = rec_by_id[d["record_id"]]
        if d["origin_stem"]:
            d["origin_key"] = ensure_paper(rec["drug_slug"], d["origin_stem"])
            d["borrowed"] = d["origin_stem"] != rec["stem"]
        else:
            d["origin_key"] = None
            d["borrowed"] = None
        params.append(d)

    pd_rows = []
    for r in conn.execute(
            f"SELECT p.* FROM pd_record p JOIN record r ON r.id = p.record_id "
            f"{w.replace('drug_slug', 'r.drug_slug')} ORDER BY p.record_id", a):
        d = dict(r)
        rec = rec_by_id[d["record_id"]]
        d["driver_record_id"] = d["driver_paper_key"] = None
        if d["driver_pk_stem"]:
            d["driver_record_id"] = pk_by_stem.get((rec["drug_slug"], d["driver_pk_stem"]))
            if d["driver_record_id"] is None:
                d["driver_paper_key"] = ensure_paper(rec["drug_slug"], d["driver_pk_stem"])
        pd_rows.append(d)

    pgx_rows = [dict(r) for r in conn.execute(
        f"SELECT p.* FROM pgx_record p JOIN record r ON r.id = p.record_id "
        f"{w.replace('drug_slug', 'r.drug_slug')} ORDER BY p.record_id", a)]

    qcodes = [dict(r) for r in conn.execute("SELECT * FROM qcode ORDER BY parameter_id")]
    conn.close()
    return {"drug": drugs, "paper": papers + sorted(extra_papers.values(), key=lambda p: p["key"]),
            "record": records, "parameter": params, "pd_record": pd_rows,
            "pgx_record": pgx_rows, "qcode": qcodes}


# ── graph ─────────────────────────────────────────────────────────────────────

SCHEMA = [
    "CREATE CONSTRAINT drug_slug IF NOT EXISTS FOR (d:Drug) REQUIRE d.slug IS UNIQUE",
    "CREATE CONSTRAINT atc_code IF NOT EXISTS FOR (a:AtcCode) REQUIRE a.code IS UNIQUE",
    "CREATE CONSTRAINT paper_key IF NOT EXISTS FOR (p:Paper) REQUIRE p.key IS UNIQUE",
    "CREATE CONSTRAINT record_id IF NOT EXISTS FOR (r:Record) REQUIRE r.id IS UNIQUE",
    "CREATE CONSTRAINT parameter_pid IF NOT EXISTS FOR (p:Parameter) REQUIRE p.pid IS UNIQUE",
    "CREATE CONSTRAINT qcode_id IF NOT EXISTS FOR (q:QCode) REQUIRE q.parameter_id IS UNIQUE",
    "CREATE CONSTRAINT gene_symbol IF NOT EXISTS FOR (g:Gene) REQUIRE g.symbol IS UNIQUE",
    "CREATE CONSTRAINT model_id IF NOT EXISTS FOR (m:Model) REQUIRE m.model_id IS UNIQUE",
    "CREATE INDEX drug_name IF NOT EXISTS FOR (d:Drug) ON (d.generic_name)",
    "CREATE INDEX paper_stem IF NOT EXISTS FOR (p:Paper) ON (p.stem)",
    "CREATE INDEX record_domain IF NOT EXISTS FOR (r:Record) ON (r.domain)",
    "CREATE INDEX parameter_name IF NOT EXISTS FOR (p:Parameter) ON (p.name)",
]

# (description, cypher over $rows) — in dependency order. Each is one UNWIND batch.
STEPS: list[tuple[str, str, str]] = [
    ("qcode", "QCode", """
        UNWIND $rows AS r
        MERGE (q:QCode {parameter_id: r.parameter_id})
        SET q.name = r.name, q.category = r.category, q.units = r.units"""),
    ("drug", "Drug", """
        UNWIND $rows AS r
        MERGE (d:Drug {slug: r.slug})
        SET d.generic_name = r.generic_name, d.is_toxin = r.is_toxin
        WITH d, r
        UNWIND r.atc_codes AS code
        MERGE (a:AtcCode {code: code})
        MERGE (d)-[:CLASSIFIED_AS]->(a)"""),
    ("paper", "Paper", """
        UNWIND $rows AS r
        MERGE (p:Paper {key: r.key})
        SET p.stem = r.stem, p.title = coalesce(r.title, p.title), p.year = coalesce(r.year, p.year),
            p.doi = coalesce(r.doi, p.doi), p.pmid = coalesce(r.pmid, p.pmid),
            p.journal = coalesce(r.journal, p.journal),
            p.license = coalesce(r.license, p.license), p.oa_status = coalesce(r.oa_status, p.oa_status)
        WITH p, r
        MATCH (d:Drug {slug: r.drug_slug})
        MERGE (d)-[:STUDIED_IN]->(p)"""),
    ("record", "Record", """
        UNWIND $rows AS r
        MERGE (x:Record {id: r.id})
        SET x.domain = r.domain, x.stem = r.stem, x.scenario = r.scenario,
            x.population = r.population, x.measured_compound = r.measured_compound,
            x.parameterization = r.parameterization, x.topology_template = r.topology_template,
            x.status = r.status, x.route_to = r.route_to, x.model_id = r.model_id
        WITH x, r
        CALL apoc.create.addLabels(x, [r.label]) YIELD node
        WITH x, r
        MATCH (d:Drug {slug: r.drug_slug})
        MERGE (x)-[:OF_DRUG]->(d)
        WITH x, r
        MATCH (p:Paper {key: r.paper_key})
        MERGE (x)-[:FROM_PAPER]->(p)
        WITH x, r
        WHERE r.model_id IS NOT NULL
        MERGE (m:Model {model_id: r.model_id})
        MERGE (x)-[:EMITTED_AS]->(m)"""),
    ("parameter", "Parameter", """
        UNWIND $rows AS r
        MERGE (p:Parameter {pid: r.pid})
        SET p.name = r.name, p.value = r.value, p.value_si = r.value_si, p.unit_si = r.unit_si,
            p.unit_verbatim = r.unit_verbatim, p.unit_canonical = r.unit_canonical,
            p.compound = r.compound, p.link_method = r.link_method, p.rse_percent = r.rse_percent,
            p.parameter_id = r.parameter_id
        WITH p, r
        MATCH (x:Record {id: r.record_id})
        MERGE (x)-[:HAS_PARAMETER]->(p)
        WITH p, r
        FOREACH (_ IN CASE WHEN r.parameter_id IS NULL THEN [] ELSE [1] END |
            MERGE (q:QCode {parameter_id: r.parameter_id})
            MERGE (p)-[:IS_A]->(q))
        WITH p, r
        WHERE r.origin_key IS NOT NULL
        MATCH (o:Paper {key: r.origin_key})
        MERGE (p)-[rel:REPORTED_IN]->(o)
        SET rel.borrowed = r.borrowed"""),
    ("pd_record", "PD", """
        UNWIND $rows AS r
        MATCH (x:Record {id: r.record_id})
        SET x.model_family = r.model_family, x.effect_form = r.effect_form, x.pd_tier = r.pd_tier,
            x.driver_kind = r.driver_kind, x.driver_pk_stem = r.driver_pk_stem,
            x.biomarker = r.biomarker
        WITH x, r
        FOREACH (_ IN CASE WHEN r.driver_record_id IS NULL THEN [] ELSE [1] END |
            MERGE (k:Record {id: r.driver_record_id})
            MERGE (x)-[d:DRIVEN_BY]->(k) SET d.kind = r.driver_kind)
        FOREACH (_ IN CASE WHEN r.driver_paper_key IS NULL THEN [] ELSE [1] END |
            MERGE (o:Paper {key: r.driver_paper_key})
            MERGE (x)-[d:DRIVEN_BY_PAPER]->(o) SET d.kind = r.driver_kind)"""),
    ("pgx_record", "PGx", """
        UNWIND $rows AS r
        MATCH (x:Record {id: r.record_id})
        SET x.gene = r.gene, x.mechanism = r.mechanism, x.applies_to = r.applies_to,
            x.target_parameter_id = r.target_parameter_id,
            x.reference_category = r.reference_category, x.routing = r.routing
        WITH x, r
        FOREACH (_ IN CASE WHEN r.gene IS NULL OR r.gene = '' THEN [] ELSE [1] END |
            MERGE (g:Gene {symbol: r.gene})
            MERGE (x)-[:FOR_GENE]->(g))
        FOREACH (_ IN CASE WHEN r.target_parameter_id IS NULL THEN [] ELSE [1] END |
            MERGE (q:QCode {parameter_id: r.target_parameter_id})
            MERGE (x)-[:MODIFIES]->(q))"""),
]

# Labels without APOC: the record step above uses apoc.create.addLabels because a label
# cannot be a parameter in plain Cypher. Without APOC installed, fall back to one
# statement per domain.
RECORD_LABEL_FALLBACK = """
    UNWIND $rows AS r
    MATCH (x:Record {id: r.id}) SET x:%s"""

ATC_CYPHER = """
    UNWIND $rows AS r
    MERGE (a:AtcCode {code: r.code})
    SET a.name = r.name, a.level = r.level, a.ddd = r.ddd, a.ddd_unit = r.ddd_unit,
        a.admin_route = r.admin_route
    WITH a, r
    WHERE r.parent IS NOT NULL
    MERGE (p:AtcCode {code: r.parent})
    MERGE (a)-[:PART_OF]->(p)"""


def _batches(rows: list[dict], n: int = BATCH):
    for i in range(0, len(rows), n):
        yield rows[i:i + n]


def load(driver, database: str, kb: dict[str, list[dict]], atc: dict[str, dict], *,
         clean: bool = False) -> dict[str, int]:
    from neo4j import exceptions as neo4j_exc

    def run(cypher: str, **params):
        return driver.execute_query(cypher, database_=database, **params)

    if clean:
        print("[neo4j] --clean: deleting every node and relationship")
        while True:
            n = run("MATCH (n) WITH n LIMIT 20000 DETACH DELETE n RETURN count(*) AS n").records[0]["n"]
            if not n:
                break
    for stmt in SCHEMA:
        run(stmt)

    has_apoc = True
    try:
        run("RETURN apoc.version() AS v")
    except neo4j_exc.ClientError:
        has_apoc = False
        print("[neo4j] APOC not installed — record labels set per domain instead")

    counts: dict[str, int] = {}
    t0 = time.perf_counter()
    if atc:
        for b in _batches(list(atc.values())):
            run(ATC_CYPHER, rows=b)
        counts["AtcCode"] = len(atc)
        print(f"[neo4j] AtcCode: {len(atc):,} nodes")

    for table, label, cypher in STEPS:
        rows = kb[table]
        if table == "record" and not has_apoc:
            cypher = cypher.replace(
                "CALL apoc.create.addLabels(x, [r.label]) YIELD node\n        WITH x, r\n", "")
        for b in _batches(rows):
            run(cypher, rows=b)
        if table == "record" and not has_apoc:
            for lab in sorted({r["label"] for r in rows}):
                for b in _batches([r for r in rows if r["label"] == lab]):
                    run(RECORD_LABEL_FALLBACK % lab, rows=b)
        counts[label] = len(rows)
        print(f"[neo4j] {label}: {len(rows):,} rows in {time.perf_counter() - t0:.1f}s")
    return counts


def summary(driver, database: str) -> None:
    q = ("MATCH (n) UNWIND labels(n) AS l RETURN l AS label, count(*) AS n ORDER BY l")
    labels = driver.execute_query(q, database_=database).records
    rels = driver.execute_query(
        "MATCH ()-[r]->() RETURN type(r) AS t, count(*) AS n ORDER BY t", database_=database).records
    print("[neo4j] graph now holds")
    for r in labels:
        print(f"    {r['label']:12s} {r['n']:8,}")
    for r in rels:
        print(f"    -[:{r['t']}]-> {r['n']:,}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=str(DEFAULT_DB), help="the SQLite export to load from")
    ap.add_argument("--drug", metavar="NAME", help="load only this drug's rows")
    ap.add_argument("--uri", default=os.environ.get("NEO4J_URI", "bolt://localhost:7687"))
    ap.add_argument("--user", default=os.environ.get("NEO4J_USER", "neo4j"))
    ap.add_argument("--password", default=os.environ.get("NEO4J_PASSWORD", "neo4j"))
    ap.add_argument("--database", default=os.environ.get("NEO4J_DATABASE", "neo4j"))
    ap.add_argument("--clean", action="store_true", help="wipe the graph before loading")
    ap.add_argument("--dry-run", action="store_true", help="read the export, print counts, write nothing")
    ap.add_argument("--schema-only", action="store_true", help="create constraints/indexes and exit")
    args = ap.parse_args()

    kb = read_kb(Path(args.db), drug=args.drug)
    atc = load_atc(ATC_CSV_DIR)
    print(f"[neo4j] {args.db}: " + "  ".join(f"{k}={len(v):,}" for k, v in kb.items()))
    if args.dry_run:
        borrowed = sum(1 for p in kb["parameter"] if p["borrowed"])
        driven = sum(1 for p in kb["pd_record"] if p["driver_record_id"] is not None)
        driven_paper = sum(1 for p in kb["pd_record"] if p["driver_paper_key"] is not None)
        genes = len({p["gene"] for p in kb["pgx_record"] if p["gene"]})
        print(f"[neo4j] dry run: {borrowed:,} borrowed parameters, {driven:,} PD→PK record links, "
              f"{driven_paper:,} PD→paper-only links, {genes:,} genes — nothing written")
        return 0

    try:
        from neo4j import GraphDatabase
    except ImportError:
        raise SystemExit("neo4j driver missing — pip install neo4j")
    driver = GraphDatabase.driver(args.uri, auth=(args.user, args.password))
    try:
        driver.verify_connectivity()
    except Exception as e:
        raise SystemExit(f"[neo4j] cannot connect to {args.uri}: {e}")

    with driver:
        if args.schema_only:
            for stmt in SCHEMA:
                driver.execute_query(stmt, database_=args.database)
            print(f"[neo4j] schema: {len(SCHEMA)} constraints/indexes")
            return 0
        load(driver, args.database, kb, atc, clean=args.clean)
        summary(driver, args.database)
    print("[neo4j] browser: http://localhost:7474 — try:\n"
          "  MATCH (d:Drug {generic_name:'tolvaptan'})<-[:OF_DRUG]-(r:PK)-[:HAS_PARAMETER]->(p)-[:IS_A]->(q)\n"
          "  RETURN r.stem, q.name, p.value, p.unit_verbatim\n"
          "  MATCH (pd:PD)-[:DRIVEN_BY]->(pk:PK)-[:FROM_PAPER]->(p) RETURN pd, pk, p LIMIT 50\n"
          "  MATCH (g:Gene)<-[:FOR_GENE]-(x:PGx)-[:MODIFIES]->(q:QCode) RETURN g.symbol, q.name, count(*)\n"
          "  MATCH (d:Drug)-[:CLASSIFIED_AS]->(:AtcCode)-[:PART_OF*]->(c:AtcCode {level:2})\n"
          "  RETURN c.name, count(DISTINCT d) ORDER BY count(DISTINCT d) DESC")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
