#!/usr/bin/env python3
"""
export/sqlite.py — the extracted knowledge as one queryable SQLite file.

WHY SQLITE, AND WHY IN THE BROWSER

The KB answers its questions today by walking YAML: every page build re-reads the same
artifacts, and a reader who wants "the absorption rate of tolvaptan, with its source" has no
way to ask. The extracted records are small — 348 drugs, ~1.5k popPK records, ~5.5k
parameters, ~4k PD and ~1.4k PGx records — so the whole corpus fits in a file a browser can
query directly over HTTP range requests. No server, no API, nothing to keep running.

SQLite specifically because it needs no new dependency (sqlite3 is stdlib) and because the
queries this exists for are joins with filters, not graph traversal:

    what is the absorption rate of X          parameter.parameter_id = 'Q49'
    which drugs have a PD model driven by PK  pd_record.driver_kind in (pk_record, cited_pk)
    which drugs have PGx acting on PK or PD   pgx_record.applies_to in (pk, pd)

PROVENANCE IS THE POINT. Every parameter carries the paper it came from, the record it
belongs to and how it was linked, because a number without its source is not what this
project produces. `link_method` is kept verbatim so a reader can tell an exact extraction
from a review gap-fill — the distinction that produced a model claiming oxypurinol while
running allopurinol's kinetics.

DETERMINISM. The docs build hashes before writing, and this file is published alongside it,
so an unchanged KB must produce an identical database or every rebuild republishes 25 MB.
Rows are inserted in sorted order, the page size is pinned, and the result is VACUUMed; the
output is then byte-compared before it replaces anything.

    python -m pharmacolib.export.sqlite --out build/pharmacolibrary.sqlite
    python -m pharmacolib.export.sqlite --source ddd --dry-run
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sqlite3
import tempfile
from pathlib import Path

import yaml

from pharmacolib import paths, status_vocab
from pharmacolib.pk import scholarv2 as v2

SCHEMA = """
CREATE TABLE drug (
  slug          TEXT PRIMARY KEY,
  generic_name  TEXT NOT NULL,
  atc_codes     TEXT,            -- comma-separated, level-5
  is_toxin      INTEGER NOT NULL DEFAULT 0
);
-- other names a reader may type for a drug: synonyms and brand names from the KB manifest,
-- lower-cased (the Query page's question box resolves "acetaminophen" or "Plavix" through it)
CREATE TABLE drug_alias (
  alias  TEXT NOT NULL,
  slug   TEXT NOT NULL REFERENCES drug(slug),
  kind   TEXT NOT NULL,           -- 'synonym' | 'brand'
  PRIMARY KEY (alias, slug)
);
CREATE TABLE paper (
  stem        TEXT NOT NULL,
  drug_slug   TEXT NOT NULL REFERENCES drug(slug),
  title       TEXT,
  year        INTEGER,
  doi         TEXT,
  pmid        TEXT,
  journal     TEXT,
  license     TEXT,            -- cc-by, cc-by-nc-nd, none, unknown … (literature.license)
  oa_status   TEXT,            -- gold | hybrid | green | bronze | closed
  PRIMARY KEY (drug_slug, stem)
);
CREATE TABLE record (
  id                 INTEGER PRIMARY KEY,
  drug_slug          TEXT NOT NULL REFERENCES drug(slug),
  stem               TEXT NOT NULL,
  scenario           TEXT,
  domain             TEXT NOT NULL,          -- pk | pd | pgx
  population         TEXT,
  measured_compound  TEXT,
  parameterization   TEXT,
  topology_template  TEXT,
  status             TEXT,                   -- the scholar's provisional_status
  route_to           TEXT,
  model_id           TEXT,                   -- the emitted Modelica/FMU id, when built
  status_label       TEXT                    -- status in the public vocabulary (STATUS.md)
);
CREATE TABLE parameter (
  record_id      INTEGER NOT NULL REFERENCES record(id),
  parameter_id   TEXT,                       -- Q-code
  name           TEXT,
  value          TEXT,                       -- as reported
  value_si       REAL,                       -- NULL when the unit did not convert
  unit_si        TEXT,                       -- the unit value_si is in: m3/s, m3, 1/s, s.
                                             -- NOT unit_canonical, which is the display unit
                                             -- (L/h) and differs by orders of magnitude.
  unit_verbatim  TEXT,
  unit_canonical TEXT,
  compound       TEXT,
  origin_stem    TEXT,                       -- which paper the value came from
  link_method    TEXT,                       -- exact | review_gapfill | …
  rse_percent    REAL
);
CREATE TABLE pd_record (
  record_id      INTEGER NOT NULL REFERENCES record(id),
  model_family   TEXT,
  effect_form    TEXT,
  pd_tier        TEXT,
  driver_kind    TEXT,                       -- pk_record | cited_pk | conc_no_pk | dose_only …
  driver_pk_stem TEXT,
  biomarker      TEXT
);
CREATE TABLE pgx_record (
  record_id           INTEGER NOT NULL REFERENCES record(id),
  gene                TEXT,
  mechanism           TEXT,
  applies_to          TEXT,                  -- pk | pd | …
  target_parameter_id TEXT,                  -- the Q-code it modifies
  reference_category  TEXT,
  routing             TEXT
);
-- What a reader searches: an entity, not a phrase. Drug names (with synonyms and brands),
-- paper titles, genes and parameter names come to about 0.5 MB — while the rendered pages are
-- 62 MB, nearly all of it generated tables that nobody searches as prose. docsify's own search
-- indexed those pages into localStorage and blew its 5 MB quota; this is the same job done
-- against the data instead of the output.
CREATE TABLE search_doc (
  kind   TEXT NOT NULL,          -- drug | synonym | paper | gene | parameter
  label  TEXT NOT NULL,          -- what the reader types
  detail TEXT,                   -- shown beside it
  href   TEXT NOT NULL           -- docsify route
);
CREATE INDEX ix_search_label ON search_doc(label COLLATE NOCASE);
CREATE TABLE qcode (
  parameter_id TEXT PRIMARY KEY,
  name         TEXT,
  category     TEXT,
  units        TEXT,
  synonyms     TEXT                          -- JSON array, as the ontology stores it
);
CREATE INDEX ix_param_qcode   ON parameter(parameter_id);
CREATE INDEX ix_param_record  ON parameter(record_id);
CREATE INDEX ix_record_drug   ON record(drug_slug, domain);
CREATE INDEX ix_record_model  ON record(model_id);
CREATE INDEX ix_pd_driver     ON pd_record(driver_kind);
CREATE INDEX ix_pgx_applies   ON pgx_record(applies_to, target_parameter_id);
"""

DOMAIN_FILES = {"pk": "_interpretv2.yaml", "pd": "_interpretpd.yaml", "pgx": "_interpretpgx.yaml"}
VALIDATE_FILES = {"pk": "_validatev2.yaml", "pd": "_validatepd.yaml", "pgx": "_validatepgx.yaml"}


def _published_brands(man: dict, d: Path) -> list:
    """The brand names this build may publish. DrugBank's product names come from its full
    database: the public build keeps only those that are EMA medicine names, as the Zenodo
    dataset does (zenodo_pack.clean_manifest); the local build keeps them all."""
    from pharmacolib import publish_profile as pp
    brands = list(man.get("brands") or [])
    if pp.drugbank_allowed() or not brands or d.name.startswith("toxin_"):
        return brands
    from pharmacolib.export import zenodo_pack
    return list(zenodo_pack.clean_manifest(man, d).get("brands") or [])


def _gene(g) -> str | None:
    """The gene symbol, without the debris of a PGx screen answer that arrived as a Python
    dict and was split on its commas ("{'CYP2D6" — three records in 2026-10)."""
    g = re.sub(r"^[{\['\"\s]+|[}\]'\"\s]+$", "", str(g or ""))
    return g or None


def _biomarker(rec: dict) -> str | None:
    """What a PD record measures. interpretpd keeps it under `response` (name, abbrev); the
    top-level `biomarker` key this column was first read from does not exist, so every row
    was NULL."""
    resp = rec.get("response") if isinstance(rec.get("response"), dict) else {}
    name = resp.get("name") or rec.get("biomarker")
    abbrev = resp.get("abbrev") or rec.get("response_abbrev")
    if name and abbrev and str(abbrev).lower() not in str(name).lower():
        return f"{name} ({abbrev})"
    return name or abbrev or None


def _read(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        return yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


_VALIDATION_KEY = {"pk": "scholar_validation", "pd": "pd_validation", "pgx": "pgx_validation"}


def _validate_status(vdata: dict, uid: str, domain: str = "pk") -> tuple:
    """(provisional_status, route_to) for a record, from its domain's validate file.

    The popPK file is keyed by STEM, not by the interpret uid — it stores one entry per paper
    under 'scholar_validation', which is why a naive uid lookup finds nothing. The PD and PGx
    files are the other way round: one entry per RECORD (the uid) under 'pd_validation' /
    'pgx_validation'. Reading them the popPK way found nothing either, so every PD and PGx
    record went out with no status.
    """
    key = str(uid).partition("::")[0] if domain == "pk" else str(uid)
    sv = ((vdata.get(key) or {}).get(_VALIDATION_KEY[domain])) or {}
    return sv.get("provisional_status"), sv.get("route_to")


def _model_id_for(drug_dir: Path, drug: str, stem: str, scenario: str) -> str | None:
    """The emitted model's id, when the engineer built one — the join to the FMU/diagram."""
    from pharmacolib.pk.engineer_agent import pk_model_id
    mid = pk_model_id(drug, stem, scenario or "reference")
    mdir = drug_dir / "models" / "modelica"
    if (mdir / f"{mid}.mo").is_file() or (mdir / "_needs_review" / f"{mid}.mo").is_file():
        return mid
    return None


def _load_qcodes(conn: sqlite3.Connection) -> int:
    path = paths.INPUTS / "pk_ontology" / "pk_parameters.csv"
    if not path.is_file():
        return 0
    rows = []
    with path.open(encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            pid = (r.get("parameter_id") or "").strip()
            if pid:
                rows.append((pid, r.get("parameter_name"), r.get("category_name"),
                             r.get("units"), r.get("parameter_synonyms")))
    rows.sort(key=lambda t: t[0])
    conn.executemany("INSERT OR REPLACE INTO qcode VALUES (?,?,?,?,?)", rows)
    return len(rows)


def _build_search(conn: sqlite3.Connection) -> int:
    """Fill search_doc from the tables already loaded — one pass, no second read of the KB."""
    rows: list[tuple] = []

    for slug, name, atc in conn.execute(
            "SELECT slug, generic_name, atc_codes FROM drug ORDER BY slug"):
        rows.append(("drug", name, atc or "", f"drugs/{slug}/"))

    # A paper is reached through the drug whose page lists it; the title is what a reader has.
    for stem, slug, title, year in conn.execute(
            "SELECT stem, drug_slug, title, year FROM paper "
            "WHERE title IS NOT NULL ORDER BY drug_slug, stem"):
        rows.append(("paper", title, f"{stem}{f' · {year}' if year else ''}", f"drugs/{slug}/"))

    # One row per (gene, drug): searching a gene should land on a drug that actually has it,
    # not on a list page that would have to be built.
    for gene, name, slug in conn.execute(
            "SELECT DISTINCT x.gene, d.generic_name, d.slug FROM pgx_record x "
            "JOIN record r ON r.id = x.record_id JOIN drug d ON d.slug = r.drug_slug "
            "WHERE x.gene IS NOT NULL ORDER BY x.gene, d.slug"):
        rows.append(("gene", gene, name, f"drugs/{slug}/"))

    # Parameter names and their 740 ontology synonyms, so "absorption rate constant" is
    # findable without knowing that Q49 exists.
    for pid, name, syn in conn.execute(
            "SELECT parameter_id, name, synonyms FROM qcode ORDER BY parameter_id"):
        if name:
            rows.append(("parameter", name, pid, "query"))
        try:
            for alt in json.loads(syn or "[]"):
                if alt and str(alt).lower() != str(name or "").lower():
                    rows.append(("parameter", str(alt), f"{pid} · {name}", "query"))
        except (ValueError, TypeError):
            pass

    # rows.extend(_catalog_rows(conn)) stays below; the aliases come before it:
    # other names a reader types — salts and BRANDS from the KB manifests ('plavix' →
    # clopidogrel's page). drug_alias is fully populated but was never indexed here,
    # so a brand returned nothing. The client shows an exact one of these as the drug
    # page's header card; detail keeps the generic name beside it for the hit list.
    for alias, kind, slug, name in conn.execute(
            "SELECT a.alias, a.kind, a.slug, d.generic_name FROM drug_alias a "
            "JOIN drug d ON d.slug = a.slug ORDER BY a.alias, a.slug"):
        rows.append((kind, alias, f"{kind} name · {name}", f"drugs/{slug}/"))

    rows.extend(_catalog_rows(conn))

    rows.sort()
    conn.executemany("INSERT INTO search_doc VALUES (?,?,?,?)", rows)
    return len(rows)


def _atc_catalog() -> tuple[dict, dict]:
    """({drug slug: primary ATC level-3 code}, {ATC code: class name}) for the WHOLE KB.

    drug_groups._atc_index() reads 23k manifests (~35 s). It is called once per database
    build, which already walks the KB, and the result is memoised for the process."""
    global _ATC_CATALOG
    if _ATC_CATALOG is not None:
        return _ATC_CATALOG
    try:
        from pharmacolib.drug_groups import _atc_index
        index = _atc_index()
    except Exception:
        index = {}
    try:
        from pharmacolib.views.atc import ATC_CSV_DIR, load_atc_names
        names = load_atc_names(ATC_CSV_DIR)
    except Exception:
        names = {}
    homes = {slug: code for code, slugs in index.items() for slug in slugs}
    _ATC_CATALOG = (homes, names)
    return _ATC_CATALOG


_ATC_CATALOG: tuple[dict, dict] | None = None


def _catalog_rows(conn: sqlite3.Connection) -> list[tuple]:
    """Search rows for what the KB KNOWS but has not extracted, plus the ATC classes.

    Only drugs carrying extracted records reach the `drug` table, so searching the sidebar for
    perindopril returned nothing — or, worse, a paper about cilazapril, a different drug that
    merely shares its class. But the site does have a place for perindopril: the ATC level-3
    page of its class, which lists every member with its counts, extracted or not. So every ATC
    drug in the KB is searchable, an unextracted one landing on that worklist, and each class is
    searchable by code and by name ("C09A", "ace inhibitors")."""
    homes, names = _atc_catalog()
    if not homes:
        return []
    rendered = {slug[len("drug_"):] if slug.startswith("drug_") else slug
                for (slug,) in conn.execute("SELECT slug FROM drug")}

    def label(code: str) -> str:
        return f"{code} {names[code].title()}" if names.get(code) else code

    rows: list[tuple] = []
    for code in sorted(set(homes.values())):
        rows.append(("atc", label(code), "ATC class", f"atc/{code}"))
    for slug, code in sorted(homes.items()):
        if slug in rendered:
            continue                       # it has a page of its own; already indexed above
        rows.append(("drug", slug.replace("_", " "),
                     f"{code} · not extracted yet", f"atc/{code}"))
    return rows


# Aliases the Query page's question parser must not read as a drug: an ordinary word that a
# manifest lists as a synonym ('same' for ademetionine).
_ALIAS_STOP = {"same"}


def _common_words() -> set[str]:
    """Lower-case English words, when the system word list is installed. A brand that is
    an ordinary word ('Wash', 'Comfort', 'Liquid', 'Emend') would turn a question into a drug
    lookup; proper nouns in the list are capitalised there, so 'Valium' and 'Prozac' stay."""
    global _WORDS
    if _WORDS is None:
        f = Path("/usr/share/dict/words")
        _WORDS = ({w for w in f.read_text(errors="ignore").split() if w.islower()}
                  if f.is_file() else set())
    return _WORDS


_WORDS: set[str] | None = None


def paper_row(stem: str, meta: dict) -> dict:
    """A paper's row from its {stem}_metadata.yaml (the full metadata stays under `meta`)."""
    year = meta.get("year")
    return {"stem": stem, "title": meta.get("title"),
            "year": int(year) if str(year or "").isdigit() else None,
            "doi": meta.get("doi"), "pmid": str(meta.get("pmid") or "") or None,
            "journal": meta.get("journal"), "license": meta.get("license"),
            "oa_status": meta.get("oa_status"), "meta": meta}


def drug_rows(d: Path, files: dict | None = None, manifest: dict | None = None,
              include_curated: bool = False) -> dict | None:
    """One drug's rows, as plain dicts — the single normalisation of its extracted records.

    build() inserts them into SQLite and export.graph_sync loads the same dicts into Neo4j,
    so the database and the graph cannot disagree about a record, its status or its
    parameters. Every record and parameter dict also carries the interpret entry it was read
    from under `src`, for the graph's extra fields (evidence locators, quotes, cross-checks);
    build() ignores it. None when the drug has nothing extracted."""
    # `files` ({stage file name: parsed content}) and `manifest` read the release packager's
    # cleaned copies instead of the drug folder, so a published table cannot disagree with the
    # published YAML (export.release_tables)
    pdir = d / "papers"
    if files is None and not pdir.is_dir():
        return None
    _yaml = _read if files is None else (lambda p: (files.get(Path(p).name) or {}))
    interp = {dom: _yaml(pdir / f) for dom, f in DOMAIN_FILES.items()}
    # hand-authored curated exemplars (papers/_curatedv2.yaml) are popPK records of status
    # `curated`; the research tables list them, the website database and the graph do not (yet)
    curated = {}
    if include_curated:
        curated = {str(k): v for k, v in (_yaml(pdir / "_curatedv2.yaml") or {}).items()
                   if isinstance(v, dict)}
        interp["pk"] = {**(interp.get("pk") or {}), **curated}
    if not any(interp.values()):
        return None                                    # nothing extracted — not in the database

    man = manifest if manifest is not None else paths.load_manifest(d)
    name = man.get("generic_name") or man.get("common_name") or paths.entity_name(d)
    slug = d.name
    drug = {"slug": slug, "generic_name": name, "atc_codes": ",".join(man.get("atc_codes") or []),
            "is_toxin": 1 if slug.startswith("toxin_") else 0}
    aliases = []
    for kind, names in (("synonym", man.get("synonyms") or []),
                        ("brand", _published_brands(man, d)[:30])):
        for a in names:
            a = re.sub(r"\s+", " ", str(a or "")).strip().lower()
            # salt forms ('clopidogrel (as besilate)') and the generic name itself add nothing
            if not a or "(" in a or a == str(name).lower() or len(a) > 60 or len(a) < 4:
                continue
            if a in _ALIAS_STOP or (kind == "brand" and a in _common_words()):
                continue
            aliases.append({"alias": a, "kind": kind})

    papers = []
    stems = sorted({str(uid).split("::")[0]
                    for recs in interp.values() for uid in recs})
    for stem in stems:
        meta = _yaml(pdir / f"{stem}_metadata.yaml")
        if meta:
            papers.append(paper_row(stem, meta))

    records = []
    for dom in ("pk", "pd", "pgx"):
        recs = interp.get(dom) or {}
        vdata = _yaml(pdir / VALIDATE_FILES[dom])
        for uid in sorted(recs):
            rec = recs[uid]
            if not isinstance(rec, dict):
                continue
            stem, _, scenario = str(uid).partition("::")
            status, route = _validate_status(vdata, uid, dom)
            if str(uid) in curated:
                status, route = "curated", None
            row = {"uid": str(uid), "stem": stem, "scenario": scenario or None, "domain": dom,
                   "population": rec.get("population"),
                   "measured_compound": rec.get("measured_compound"),
                   "parameterization": rec.get("parameterization"),
                   "topology_template": rec.get("topology_template"),
                   "status": status, "route_to": route,
                   "model_id": (rec.get("model_id") if str(uid) in curated
                                else _model_id_for(d, name, stem, scenario)) if dom == "pk" else None,
                   "parameters": [], "pd": None, "pgx": None, "src": rec}
            for p in rec.get("parameters") or []:
                if not isinstance(p, dict):
                    continue
                row["parameters"].append({
                    "parameter_id": p.get("parameter_id"),
                    "name": p.get("name") or p.get("parameter_name"),
                    "value": None if p.get("value") is None else str(p.get("value")),
                    "value_si": _num(p.get("value_si")),
                    # unit_si describes value_si, so it is NULL whenever that is: a row
                    # whose conversion failed has no SI magnitude to put a unit on, and
                    # labelling it with the unit it WOULD have had invites exactly the
                    # arithmetic this column exists to prevent.
                    "unit_si": (v2.si_unit(p.get("unit_dimension"), p.get("unit_canonical"),
                                           p.get("unit_verbatim"))
                                if _num(p.get("value_si")) is not None else None),
                    "unit_verbatim": p.get("unit_verbatim"),
                    "unit_canonical": p.get("unit_canonical"), "compound": p.get("compound"),
                    "origin_stem": p.get("origin_stem"), "link_method": p.get("link_method"),
                    "rse_percent": _num(p.get("rse_percent")), "src": p})
            if dom == "pd":
                drv = rec.get("driver") or {}
                row["pd"] = {"model_family": rec.get("model_family"),
                             "effect_form": rec.get("effect_form"), "pd_tier": rec.get("pd_tier"),
                             "driver_kind": drv.get("kind"), "driver_pk_stem": drv.get("pk_stem"),
                             "biomarker": _biomarker(rec)}
            elif dom == "pgx":
                row["pgx"] = {"gene": _gene(rec.get("gene")), "mechanism": rec.get("mechanism"),
                              "applies_to": rec.get("applies_to"),
                              "target_parameter_id": rec.get("target_parameter_id"),
                              "reference_category": rec.get("reference_category"),
                              "routing": rec.get("routing")}
            records.append(row)
    return {"drug": drug, "aliases": aliases, "papers": papers, "records": records,
            "manifest": man}


_PARAM_COLS = ("parameter_id", "name", "value", "value_si", "unit_si", "unit_verbatim",
               "unit_canonical", "compound", "origin_stem", "link_method", "rse_percent")
_PD_COLS = ("model_family", "effect_form", "pd_tier", "driver_kind", "driver_pk_stem", "biomarker")
_PGX_COLS = ("gene", "mechanism", "applies_to", "target_parameter_id", "reference_category",
             "routing")


def build(out_path: Path, *, source: str = "all", include_toxins: bool = True) -> dict:
    """Write the database. Returns row counts."""
    tmp = Path(tempfile.mkdtemp()) / "kb.sqlite"
    conn = sqlite3.connect(tmp)
    # Pinned so the file does not change shape between machines or sqlite builds.
    conn.execute("PRAGMA page_size = 4096")
    conn.executescript(SCHEMA)

    dirs = list(paths.resolve_source_dirs(source))
    if include_toxins:
        dirs += list(paths.iter_toxin_dirs())
    # Sorted, so row ids are a function of the KB and not of directory iteration order.
    dirs = sorted({d for d in dirs if d is not None}, key=lambda p: p.name)

    st = {"drugs": 0, "papers": 0, "records": 0, "parameters": 0, "pd": 0, "pgx": 0}
    rid = 0
    for d in dirs:
        rows = drug_rows(d)
        if rows is None:
            continue
        dr, slug = rows["drug"], rows["drug"]["slug"]
        conn.execute("INSERT OR REPLACE INTO drug VALUES (?,?,?,?)",
                     (slug, dr["generic_name"], dr["atc_codes"], dr["is_toxin"]))
        st["drugs"] += 1
        for a in rows["aliases"]:
            conn.execute("INSERT OR IGNORE INTO drug_alias VALUES (?,?,?)",
                         (a["alias"], slug, a["kind"]))
        for p in rows["papers"]:
            conn.execute("INSERT OR REPLACE INTO paper VALUES (?,?,?,?,?,?,?,?,?)",
                         (p["stem"], slug, p["title"], p["year"], p["doi"], p["pmid"],
                          p["journal"], p["license"], p["oa_status"]))
            st["papers"] += 1
        for r in rows["records"]:
            rid += 1
            conn.execute(
                "INSERT INTO record VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (rid, slug, r["stem"], r["scenario"], r["domain"], r["population"],
                 r["measured_compound"], r["parameterization"], r["topology_template"],
                 r["status"], r["route_to"], r["model_id"], status_vocab.label(r["status"])))
            st["records"] += 1
            for p in r["parameters"]:
                conn.execute("INSERT INTO parameter VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                             (rid, *(p[c] for c in _PARAM_COLS)))
                st["parameters"] += 1
            if r["pd"] is not None:
                conn.execute("INSERT INTO pd_record VALUES (?,?,?,?,?,?,?)",
                             (rid, *(r["pd"][c] for c in _PD_COLS)))
                st["pd"] += 1
            elif r["pgx"] is not None:
                conn.execute("INSERT INTO pgx_record VALUES (?,?,?,?,?,?,?)",
                             (rid, *(r["pgx"][c] for c in _PGX_COLS)))
                st["pgx"] += 1

    st["qcodes"] = _load_qcodes(conn)
    # A brand sold under several active ingredients (multivitamins: 'prenatal plus' x 12)
    # names none of them.
    conn.execute("DELETE FROM drug_alias WHERE kind = 'brand' AND alias IN "
                 "(SELECT alias FROM drug_alias GROUP BY alias HAVING count(*) > 3)")
    st["search_docs"] = _build_search(conn)
    conn.commit()
    conn.execute("VACUUM")          # stable layout, no freelist noise
    conn.close()

    data = tmp.read_bytes()
    st["bytes"] = len(data)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    # Byte-compare before replacing: this file is published next to pages the docs build
    # hashes, and republishing 25 MB on every rebuild would churn the site repo.
    st["changed"] = not (out_path.is_file() and out_path.read_bytes() == data)
    if st["changed"]:
        out_path.write_bytes(data)
    return st


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="build/pharmacolibrary.sqlite")
    ap.add_argument("--source", default="all")
    ap.add_argument("--no-toxins", action="store_true")
    ap.add_argument("--dry-run", action="store_true", help="build into a temp file; write nothing")
    args = ap.parse_args()

    out = Path(tempfile.mkdtemp()) / "dry.sqlite" if args.dry_run else Path(args.out)
    st = build(out, source=args.source, include_toxins=not args.no_toxins)
    print(f"[sqlite] drugs={st['drugs']} papers={st['papers']} records={st['records']} "
          f"parameters={st['parameters']} pd={st['pd']} pgx={st['pgx']} qcodes={st['qcodes']} "
          f"search={st.get('search_docs', 0)}")
    print(f"[sqlite] {st['bytes'] / 1e6:.1f} MB -> {out}"
          + ("" if args.dry_run else ("  (changed)" if st["changed"] else "  (unchanged)")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
