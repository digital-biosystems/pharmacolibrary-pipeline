"""export/release_tables.py — the flat tables of the research dataset (release item 4).

`drug`, `paper`, `record`, `parameter`, `pd_record`, `pgx_record` (+ `qcode`, the ontology) as CSV
files and as one SQLite database, under CC BY 4.0. They are built from the CLEANED copies of the
stage files the packager writes into the tar shards — not from the knowledge base — so a table
cannot carry what the YAML does not: no DrugBank full-database field, no word cut for licence
reasons, no abstract. The same `export.sqlite.drug_rows` normalisation that feeds the website
database reads those copies, so the two cannot disagree about a record.

`verify_tables` recounts the records and parameters from the YAML inside the packed shards and
compares them with the CSV and the database; the build fails on a mismatch.
"""
from __future__ import annotations

import csv
import io
import json
import sqlite3
import tarfile
from collections import Counter
from pathlib import Path

import yaml

from pharmacolib import paths, release_numbers, status_vocab
from pharmacolib.export import sqlite as dbx

TABLES = {
    "drug": ["slug", "kb_root", "generic_name", "atc_codes", "drugbank_id"],
    "paper": ["drug_slug", "stem", "paper_key", "doi", "pmid", "title", "year", "journal",
              "license", "file_license", "oa_status", "license_checked"],
    "record": ["id", "drug_slug", "stem", "scenario", "domain", "doi", "pmid", "population",
               "measured_compound", "parameterization", "topology_template", "validate_status",
               "status_label", "reviewer_status", "reviewer_label", "final_status", "final_label",
               "record_key", "counted", "reviewer_route_to",
               "reviewer_blocking_reasons", "xcheck_verdict", "xcheck_agreement_rate",
               "xcheck_n_readers", "xcheck_models", "model_id"],
    "parameter": ["record_id", "parameter_id", "name", "value_verbatim", "unit_verbatim",
                  "unit_canonical", "value_si", "unit_si", "iiv_value", "iiv_statistic",
                  "iiv_rse_percent", "rse_percent", "compound", "origin_stem", "link_method",
                  "source"],
    "pd_record": ["record_id", "model_family", "effect_form", "pd_tier", "driver_kind",
                  "driver_pk_stem", "biomarker"],
    "pgx_record": ["record_id", "gene", "mechanism", "applies_to", "target_parameter_id",
                   "reference_category", "routing"],
}
SQL_TYPES = {"id": "INTEGER PRIMARY KEY", "record_id": "INTEGER", "value_si": "REAL",
             "iiv_rse_percent": "REAL", "rse_percent": "REAL", "iiv_value": "REAL",
             "xcheck_agreement_rate": "REAL", "xcheck_n_readers": "INTEGER", "year": "INTEGER",
             "counted": "INTEGER"}
STAGE_FILES = ("_interpretv2.yaml", "_interpretpd.yaml", "_interpretpgx.yaml", "_validatev2.yaml",
               "_validatepd.yaml", "_validatepgx.yaml", "_reviewv2.yaml", "_reviewpd.yaml")
INTERPRET_FILES = ("_interpretv2.yaml", "_interpretpd.yaml", "_interpretpgx.yaml", "_curatedv2.yaml")


def _paper_key(meta: dict, stem: str) -> str:
    doi = str(meta.get("doi") or "").strip().lower()
    if doi:
        return "doi:" + doi
    pmid = str(meta.get("pmid") or "").strip()
    return f"pmid:{pmid}" if pmid else "stem:" + stem


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _xcheck(src: dict) -> tuple:
    cc = (src or {}).get("cross_check") or {}
    comb = cc.get("combined") or {}
    verdict = comb.get("verdict") or cc.get("reliability") or "unchecked"
    return (verdict, cc.get("agreement_rate"), comb.get("n_readers"),
            ";".join(comb.get("models") or []))


def _review_of(files: dict, domain: str, uid: str) -> dict:
    if domain == "pk":
        stem, _, sc = uid.partition("::")
        return ((files.get("_reviewv2.yaml") or {}).get(f"{stem}::{sc or 'reference'}") or {}).get("review") or {}
    if domain == "pd":
        e = (files.get("_reviewpd.yaml") or {}).get(uid) or {}
        return e.get("review") if isinstance(e.get("review"), dict) else e
    return {}


class Collector:
    """Rows of the six tables, drug by drug, from cleaned stage content."""

    def __init__(self):
        self.rows = {t: [] for t in TABLES}
        self.rid = 0
        self.review_status: Counter = Counter()
        self.domain: Counter = Counter()
        self.num_rows: list[dict] = []        # one per record row (the table-side check of numbers())
        self.docs: list[dict] = []            # per drug: the website's own counting (docs.build)
        self.drug_domain: dict[str, Counter] = {}

    def add_drug(self, rel: str, d: Path, manifest: dict, files: dict) -> Counter:
        """Add one drug (rel = 'drugs/drug_x', d its folder); returns its record count by domain."""
        out = dbx.drug_rows(Path(d), files=files, manifest=manifest or {}, include_curated=True)
        got: Counter = Counter()
        if out is None:
            return got
        dr = out["drug"]
        self.rows["drug"].append({"slug": dr["slug"], "kb_root": rel.split("/")[0],
                                  "generic_name": dr["generic_name"], "atc_codes": dr["atc_codes"],
                                  "drugbank_id": (manifest or {}).get("drugbank_id") or ""})
        metas = {p["stem"]: p for p in out["papers"]}
        dn = self._docs_numbers(d, dr["generic_name"])
        if dn is not None:
            self.docs.append(dn)
        st = (dn or {}).get("statuses") or {"pk": {}, "pd": {}, "pgx": {}}
        for p in out["papers"]:
            m = p["meta"]
            ev = m.get("license_evidence") or {}
            self.rows["paper"].append({
                "drug_slug": dr["slug"], "stem": p["stem"], "paper_key": _paper_key(m, p["stem"]),
                "doi": p["doi"], "pmid": p["pmid"], "title": p["title"], "year": p["year"],
                "journal": p["journal"], "license": p["license"],
                "file_license": ev.get("file_license") or "", "oa_status": p["oa_status"],
                "license_checked": m.get("license_checked") or ""})
        for r in out["records"]:
            self.rid += 1
            meta = (metas.get(r["stem"]) or {})
            rv = _review_of(files, r["domain"], r["uid"])
            verdict, rate, n_readers, models = _xcheck(r["src"])
            rstatus = rv.get("final_status") or ""
            # the status the website counts (release_numbers.py): its own, from docs.build, which
            # also knows a stale review, a biomarker review and a phenotype supplement; a row the
            # website does not list on its own (a supplement) keeps the plain rule and is not counted
            if r["domain"] == "pk":
                hit = st["pk"].get((r["stem"], r["scenario"] or "reference"))
                final, rkey = (hit, f"{r['stem']}::{r['scenario'] or 'reference'}") if hit is not None else (None, "")
            elif r["domain"] == "pd":
                hit = st["pd"].get(r["uid"])
                final, rkey = (hit, r["uid"]) if hit is not None else (None, "")
            else:
                hit = st["pgx"].get(r["uid"])
                final, rkey = (hit[1], hit[0]) if hit is not None else (None, "")
            counted = 1 if (final is not None and release_numbers.bucket(final) == "counted") else 0
            if final is None:
                final = rstatus or r["status"] or ""
            self.review_status[rstatus or "(none)"] += 1
            self.domain[r["domain"]] += 1
            got[r["domain"]] += 1
            self.rows["record"].append({
                "id": self.rid, "drug_slug": dr["slug"], "stem": r["stem"],
                "scenario": r["scenario"] or "", "domain": r["domain"],
                "doi": meta.get("doi") or "", "pmid": meta.get("pmid") or "",
                "population": r["population"] or "", "measured_compound": r["measured_compound"] or "",
                "parameterization": r["parameterization"] or "",
                "topology_template": r["topology_template"] or "",
                "validate_status": r["status"] or "", "status_label": status_vocab.label(r["status"]),
                "reviewer_status": rstatus, "reviewer_label": status_vocab.label(rstatus) if rstatus else "",
                "final_status": final, "final_label": status_vocab.label(final) if final else "",
                "record_key": rkey, "counted": counted,
                "reviewer_route_to": rv.get("route_to") or "",
                "reviewer_blocking_reasons": ";".join(str(b) for b in rv.get("blocking_reasons") or []),
                "xcheck_verdict": verdict, "xcheck_agreement_rate": rate if rate is not None else "",
                "xcheck_n_readers": n_readers if n_readers is not None else "",
                "xcheck_models": models, "model_id": r["model_id"] or ""})
            self.num_rows.append({"rid": self.rid, "domain": r["domain"], "drug": dr["slug"],
                                  "key": rkey, "counted": counted})
            for p in r["parameters"]:
                src = p.get("src") or {}
                iiv = src.get("iiv") if isinstance(src.get("iiv"), dict) else {}
                loc = src.get("source")
                self.rows["parameter"].append({
                    "record_id": self.rid, "parameter_id": p["parameter_id"], "name": p["name"],
                    "value_verbatim": p["value"], "unit_verbatim": p["unit_verbatim"],
                    "unit_canonical": p["unit_canonical"], "value_si": p["value_si"],
                    "unit_si": p["unit_si"], "iiv_value": _num(iiv.get("value")) if iiv else None,
                    "iiv_statistic": iiv.get("statistic") or "" if iiv else "",
                    "iiv_rse_percent": _num(iiv.get("rse_percent")) if iiv else None,
                    "rse_percent": p["rse_percent"], "compound": p["compound"],
                    "origin_stem": p["origin_stem"], "link_method": p["link_method"],
                    "source": ";".join(str(x) for x in loc) if isinstance(loc, list) else (loc or "")})
            if r["pd"] is not None:
                self.rows["pd_record"].append({"record_id": self.rid, **r["pd"]})
            elif r["pgx"] is not None:
                self.rows["pgx_record"].append({"record_id": self.rid, **r["pgx"]})
        self.drug_domain[rel] = got
        return got

    @staticmethod
    def _docs_numbers(d: Path, name: str) -> dict | None:
        """One drug's numbers by the website's own counting (docs.build._record_numbers and
        friends), so the release and the website cannot count differently. None when the
        drug's artifacts cannot be read."""
        import os
        from pharmacolib.docs import build as B
        saved = os.environ.get("PHARMACOLIB_TOXIN_MODE")
        os.environ["PHARMACOLIB_TOXIN_MODE"] = "0"
        try:
            a = B.Artifacts(paths.kb_root(), Path(d).name.removeprefix("drug_"))
            if not a.exists:
                return None
            recs = B._records(a, name)
            tally, counts, papers, params = B._record_numbers(a, recs, a.dir.name)
            return {"tally": tally, "papers": papers, "parameters": params,
                    "models": B._model_file_counts(a), "statuses": B.record_statuses(a, recs)}
        except Exception as e:                       # a drug the docs cannot read is not counted
            print(f"[tables] docs counting skipped for {d}: {type(e).__name__}: {e}")
            return None
        finally:
            if saved is None:
                os.environ.pop("PHARMACOLIB_TOXIN_MODE", None)
            else:
                os.environ["PHARMACOLIB_TOXIN_MODE"] = saved

    def numbers(self) -> dict:
        """The headline numbers of this release (scope `drugs`: the research dataset holds no
        toxins), on the definitions of release_numbers.py and counted by the website's own code,
        plus the record rows of every status. `check()` holds them to the `counted` column."""
        out = {"scope": "drugs",
               **{d: {"counted": 0, "rejected": 0, "other": 0} for d in release_numbers.DOMAINS}}
        papers, drugs = set(), 0
        params = {"counted": 0, "all": 0}
        models = {"pk": 0, "pd": 0, "pgx": 0, "quarantined": 0}
        with_models = 0
        for dn in self.docs:
            n = 0
            for dom in release_numbers.DOMAINS:
                t = dn["tally"][dom]
                for name, v in zip(("counted", "rejected", "other"), t):
                    out[dom][name] += v
                n += t[0]
            if n:
                drugs += 1
                papers.update(dn["papers"])
            params["counted"] += dn["parameters"]["counted"]
            params["all"] += dn["parameters"]["all"]
            for k in models:
                models[k] += dn["models"].get(k, 0)
            with_models += 1 if sum(dn["models"].values()) else 0
        out["drugs"], out["papers"] = drugs, len(papers)
        out["record_rows"] = {d: sum(1 for r in self.rows["record"] if r["domain"] == d)
                              for d in release_numbers.DOMAINS}
        out["drugs_with_record_rows"] = len({r["drug_slug"] for r in self.rows["record"]})
        # what the record table's rows are, per domain: of a counted record, of a rejected one, a row
        # the website does not list on its own (a phenotype supplement: empty record_key), or other
        by = {d: {"counted": 0, "rejected": 0, "unlisted": 0, "other": 0} for d in release_numbers.DOMAINS}
        for r in self.rows["record"]:
            k = ("unlisted" if not r["record_key"] else
                 "counted" if r["counted"] else
                 "rejected" if release_numbers.bucket(r["final_status"]) == "rejected" else "other")
            by[r["domain"]][k] += 1
        out["record_rows_by_kind"] = by
        # parameter values: the table's rows, and those of a counted record
        counted_ids = {r["rid"] for r in self.num_rows if r["counted"]}
        out["parameters"] = {"rows": len(self.rows["parameter"]),
                             "counted": sum(1 for p in self.rows["parameter"]
                                            if p["record_id"] in counted_ids),
                             "counted_by_website": params["counted"]}
        out["models"] = {"generated_modelica": sum(models.values()), "by_kind": models,
                         "drugs_with_models": with_models}
        return out

    def check(self) -> list[str]:
        """Problems: the counted column of the tables must give the numbers() above."""
        nb = self.numbers()
        seen = {d: {(r["drug"], r["key"]) for r in self.num_rows if r["counted"] and r["domain"] == d}
                for d in release_numbers.DOMAINS}
        bad = []
        for d in release_numbers.DOMAINS:
            if len(seen[d]) != nb[d]["counted"]:
                bad.append(f"counted {d}: tables {len(seen[d])}, website counting {nb[d]['counted']}")
        if nb["parameters"]["counted"] != nb["parameters"]["counted_by_website"]:
            bad.append(f"counted parameter values: tables {nb['parameters']['counted']}, "
                       f"website counting {nb['parameters']['counted_by_website']}")
        return bad

    # ── output ──────────────────────────────────────────────────────────────────────────
    def write_csv(self, out: Path, prefix: str = "pharmacolibrary") -> dict[str, int]:
        """`{prefix}-{table}.csv` for every table, at the release root."""
        out.mkdir(parents=True, exist_ok=True)
        n = {}
        for t, cols in TABLES.items():
            rows = sorted(self.rows[t], key=lambda r: tuple(str(r.get(c) if r.get(c) is not None else "")
                                                            for c in cols[:2]))
            with (out / f"{prefix}-{t}.csv").open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
                w.writeheader()
                for r in rows:
                    w.writerow({c: ("" if r.get(c) is None else r.get(c)) for c in cols})
            n[t] = len(rows)
        return n

    def write_sqlite(self, path: Path, release: dict) -> dict[str, int]:
        if path.exists():
            path.unlink()
        conn = sqlite3.connect(path)
        conn.execute("PRAGMA page_size = 4096")
        for t, cols in TABLES.items():
            defs = ", ".join(f"{c} {SQL_TYPES.get(c, 'TEXT')}" for c in cols)
            conn.execute(f"CREATE TABLE {t} ({defs})")
        for t, cols in TABLES.items():
            ph = ",".join("?" * len(cols))
            conn.executemany(f"INSERT INTO {t} VALUES ({ph})",
                             [tuple(r.get(c) for c in cols) for r in self.rows[t]])
        conn.executescript("""
            CREATE INDEX ix_param_qcode ON parameter(parameter_id);
            CREATE INDEX ix_param_record ON parameter(record_id);
            CREATE INDEX ix_record_drug ON record(drug_slug, domain);
            CREATE INDEX ix_record_status ON record(reviewer_status);
            CREATE INDEX ix_paper_drug ON paper(drug_slug, stem);
        """)
        conn.execute("CREATE TABLE qcode (parameter_id TEXT PRIMARY KEY, name TEXT, category TEXT, "
                     "units TEXT, synonyms TEXT)")
        dbx_conn = conn
        dbx._load_qcodes(dbx_conn)
        conn.execute("CREATE TABLE release (key TEXT PRIMARY KEY, value TEXT)")
        conn.executemany("INSERT INTO release VALUES (?,?)",
                         [(k, json.dumps(v) if not isinstance(v, str) else v)
                          for k, v in sorted(release.items())])
        conn.commit()
        conn.execute("VACUUM")
        n = {t: conn.execute(f"SELECT count(*) FROM {t}").fetchone()[0] for t in TABLES}
        conn.close()
        return n


# ── verification against the YAML inside the shards ─────────────────────────────────────

def count_yaml_source(shards: list[Path]) -> dict[str, int]:
    """Records, parameters, PD and PGx records, counted straight from the interpret files
    inside the tar shards — by plain loops, not by the code that built the tables."""
    n = Counter()
    for sh in shards:
        with tarfile.open(sh, "r:*") as tf:
            for m in tf:
                name = m.name.rsplit("/", 1)[-1]
                if not m.isfile() or name not in INTERPRET_FILES or "/papers/" not in m.name:
                    continue
                data = yaml.load(tf.extractfile(m).read().decode("utf-8"),
                                 Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader)) or {}
                for rec in data.values():
                    if not isinstance(rec, dict):
                        continue
                    n["record"] += 1
                    n["parameter"] += sum(1 for p in rec.get("parameters") or [] if isinstance(p, dict))
                    if name == "_interpretpd.yaml":
                        n["pd_record"] += 1
                    elif name == "_interpretpgx.yaml":
                        n["pgx_record"] += 1
    return dict(n)


def source_counts(files_by_drug: list[dict]) -> dict[str, int]:
    """The same counts from the cleaned stage content the packager wrote into the shards, by
    plain loops (used when the shards are no longer on disk, e.g. after an upload)."""
    n = Counter()
    for files in files_by_drug:
        for name in INTERPRET_FILES:
            for rec in (files.get(name) or {}).values():
                if not isinstance(rec, dict):
                    continue
                n["record"] += 1
                n["parameter"] += sum(1 for p in rec.get("parameters") or [] if isinstance(p, dict))
                if name == "_interpretpd.yaml":
                    n["pd_record"] += 1
                elif name == "_interpretpgx.yaml":
                    n["pgx_record"] += 1
    return dict(n)


def verify_tables(out: Path, shards: list[Path] | None = None, expected: dict | None = None,
                  prefix: str = "pharmacolibrary") -> list[str]:
    """Problems found comparing CSV, SQLite and the YAML source — the YAML inside *shards* when
    given, else the *expected* counts (source_counts). Empty list = consistent."""
    src = count_yaml_source(shards) if shards else dict(expected or {})
    problems = []
    csvn = {}
    for t in ("record", "parameter", "pd_record", "pgx_record"):
        with (out / f"{prefix}-{t}.csv").open(encoding="utf-8", newline="") as fh:
            csvn[t] = sum(1 for _ in csv.DictReader(fh))
    conn = sqlite3.connect(next(out.glob(f"{prefix}-*.sqlite")))
    try:
        for t in csvn:
            sqln = conn.execute(f"SELECT count(*) FROM {t}").fetchone()[0]
            want = src.get(t, 0)
            if not (csvn[t] == sqln == want):
                problems.append(f"{t}: YAML source {want}, CSV {csvn[t]}, SQLite {sqln}")
    finally:
        conn.close()
    return problems
