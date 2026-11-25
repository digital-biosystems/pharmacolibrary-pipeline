#!/usr/bin/env python3
"""
rag/tools.py — the two tools an answer is allowed to be built from.

    sql(query)                     rows from the KB export — the ONLY source of numbers
    search(query, drug, kind, k)   chunks from the corpus — prose, citations, figures

THE INVARIANT

Every number in an answer comes from `sql`. Retrieval supplies explanation, provenance and
pictures; it never supplies a digit. This is not a stylistic preference — a model reading
"CL/F was 11.4 L/h" out of a retrieved page will also happily read it out of a paragraph
about a different population, a different analyte, or a review quoting someone else, and the
result is indistinguishable from an extraction. The extracted store already resolved those
distinctions, carries link_method to say how, and is what the rest of this project is for.

So the tools are deliberately asymmetric: `sql` returns typed rows that get rendered
verbatim beneath the answer, and `search` returns text that is explicitly labelled as
context to reason about rather than to quote figures from.

SQL SAFETY. The connection is opened read-only, one statement only, SELECT or WITH only, and
a LIMIT is forced if the model forgets one. The model is not an attacker, but it is an
enthusiastic writer of `SELECT *` against a 23,327-row table, and a runaway result would
blow the context window rather than the database.
"""
from __future__ import annotations

import json
import re
import sqlite3
from pathlib import Path

from pharmacolib.rag import store as store_mod
from pharmacolib import paths
from pharmacolib.rag.store import Store



def _default_kb() -> Path:
    # A function so the exported demo can resolve its data directory lazily (see store.py).
    return paths.REPO_ROOT / "data" / "rag" / "kb.sqlite"
MAX_ROWS = 60

# Kept short on purpose: a schema dump of every column costs context on every turn and buys
# little — the column names are guessable from these five lines, and a wrong guess surfaces
# as a SQL error the model can read and correct.
SCHEMA_HINT = """\
drug(slug, generic_name, atc_codes, is_toxin)
paper(stem, drug_slug, title, year, doi, pmid, journal)
record(id, drug_slug, stem, scenario, domain, population, measured_compound,
       parameterization, topology_template, status, route_to, model_id)   domain: pk|pd|pgx
parameter(record_id, parameter_id, name, value, value_si, unit_si, unit_verbatim,
          unit_canonical, compound, origin_stem, link_method, rse_percent)
pd_record(record_id, model_family, effect_form, pd_tier, driver_kind, driver_pk_stem, biomarker)
pgx_record(record_id, gene, mechanism, applies_to, target_parameter_id, reference_category, routing)
qcode(parameter_id, name, category, units, synonyms)

Join with: record.drug_slug = drug.slug, parameter.record_id = record.id.
link_method='exact' means read from that paper; 'review_gapfill' means borrowed from a review.
value_si is in SI BASE units and comparable across papers — but it is NOT in
unit_canonical. unit_canonical is the display unit (L/h); unit_si names what value_si is
actually in (m3/s, m3, 1/s, s), and the two differ by orders of magnitude. Quote `value`
with `unit_verbatim` when reporting what a paper said, and use value_si only to COMPARE.
value_si is NULL for every PD parameter and for roughly half of PK, so filter on
value_si IS NOT NULL before comparing magnitudes.

This is SQLite: there is no ILIKE (use lower(x) LIKE lower('%y%')), no RIGHT JOIN, and no
regexp. drug.slug is prefixed — 'drug_tolvaptan', not 'tolvaptan' — so match on
drug.generic_name and let the join find the slug. A working shape to start from:

  SELECT d.generic_name, p.name, p.value, p.unit_verbatim, p.link_method, r.stem
  FROM parameter p JOIN record r ON r.id = p.record_id JOIN drug d ON d.slug = r.drug_slug
  WHERE lower(d.generic_name) = 'tolvaptan' AND p.parameter_id = 'Q22'

Q-codes name the parameter: Q22 CL, Q27 CL/F, Q49 ka, Q61/63/76 volumes, Q321 EC50.
Look one up with: SELECT parameter_id, name FROM qcode WHERE lower(name) LIKE '%clear%'."""

TOOL_SPEC = [
    {
        "type": "function",
        "function": {
            "name": "sql",
            "description": (
                "Run one read-only SELECT against the extracted knowledge base and return "
                "rows. This is the ONLY source of numeric values, parameter estimates, "
                "counts and comparisons. Schema:\n" + SCHEMA_HINT),
            "parameters": {
                "type": "object",
                "properties": {
                    "query": {"type": "string", "description": "a single SELECT statement"},
                },
                "required": ["query"],
            },
        },
    },
    {
        "type": "function",
        "function": {
            "name": "search",
            "description": (
                "Search the paper corpus for passages: full text, table markdown, figure "
                "captions, digitized chart descriptions, extracted-record cards and the "
                "pipeline's own screening verdicts. Use it for explanation, methods, model "
                "structure, and to cite where something is stated. Do NOT take numeric "
                "values from the passages it returns — get those with sql."),
            "parameters": {
                "type": "object",
                "properties": {
                    "query": {"type": "string",
                              "description": ("what to look for; leave empty to LIST "
                                              "everything matching drug/kind instead")},
                    "drug": {"type": "string", "description": "generic name, e.g. tolvaptan"},
                    "kind": {
                        "type": "string",
                        "description": ("restrict to one kind: fulltext, caption, table, "
                                        "chart, record, verdict, abstract. Use 'verdict' to "
                                        "ask why a paper was or was not extracted."),
                    },
                    "k": {"type": "integer", "description": "how many passages (default 6)"},
                },
                "required": ["query"],
            },
        },
    },
]

_FORBIDDEN = re.compile(
    r"\b(attach|detach|pragma|insert|update|delete|drop|create|alter|replace|vacuum|"
    r"reindex|analyze)\b", re.I)


class SqlError(Exception):
    pass


def _check_sql(query: str) -> str:
    q = query.strip().rstrip(";").strip()
    if not q:
        raise SqlError("empty query")
    if ";" in q:
        raise SqlError("one statement only")
    if not re.match(r"(?is)^\s*(select|with)\b", q):
        raise SqlError("only SELECT (or WITH ... SELECT) is allowed")
    if _FORBIDDEN.search(q):
        raise SqlError("read-only: no schema or data modification")
    if not re.search(r"(?is)\blimit\s+\d+\s*$", q):
        q += f" LIMIT {MAX_ROWS}"
    return q


class Tools:
    """The tool surface, plus a transcript of what was actually called."""

    def __init__(self, *, kb: Path | None = None, store: Store | None = None):
        self.kb_path = Path(kb or _default_kb())
        if not self.kb_path.is_file():
            raise SystemExit(
                f"[tools] {self.kb_path} missing — build it with:\n"
                f"    python -m pharmacolib.export.sqlite --out {self.kb_path}")
        self.conn = sqlite3.connect(f"file:{self.kb_path}?mode=ro", uri=True)
        self.conn.row_factory = sqlite3.Row
        self.store = store if store is not None else Store()
        self.calls: list[dict] = []

    # ── sql ────────────────────────────────────────────────────────────────────────────

    def sql(self, query: str) -> dict:
        try:
            safe = _check_sql(query)
            cur = self.conn.execute(safe)
            rows = [dict(r) for r in cur.fetchmany(MAX_ROWS)]
            out = {"sql": safe, "columns": [d[0] for d in (cur.description or [])],
                   "rows": rows, "n": len(rows)}
        except (SqlError, sqlite3.Error) as e:
            # Errors are returned, not raised: the model reads them and rewrites the query,
            # which is the whole reason the schema hint can stay short.
            out = {"sql": query, "error": f"{type(e).__name__}: {e}", "rows": [], "n": 0}
        self.calls.append({"tool": "sql", "args": {"query": query}, "result": out})
        return out

    # ── search ─────────────────────────────────────────────────────────────────────────

    def search(self, query: str, drug: str | None = None, kind: str | None = None,
               k: int = 6) -> dict:
        hits = self.store.search(query, drug=drug, kind=kind, k=max(1, min(int(k or 6), 12)))
        passages = [{
            "cite": h.cite, "drug": h.drug, "paper": h.stem, "kind": h.kind,
            "section": h.section, "asset": h.asset_path,
            # Truncated: a whole table is 8k characters and three of them would crowd out the
            # conversation. The citation lets a reader open the original. A locked hit
            # (not openly licensed, no key) keeps its citation and says why the text is gone.
            "text": store_mod.LOCKED_TEXT if h.locked else h.text[:900],
            "locked": h.locked,
        } for h in hits]
        out = {"query": query, "drug": drug, "kind": kind, "n": len(passages),
               "passages": passages}
        self.calls.append({"tool": "search",
                           "args": {"query": query, "drug": drug, "kind": kind, "k": k},
                           "result": out})
        return out

    # ── dispatch ───────────────────────────────────────────────────────────────────────

    def call(self, name: str, args: dict) -> dict:
        if name == "sql":
            return self.sql(str(args.get("query", "")))
        if name == "search":
            return self.search(str(args.get("query", "")), drug=args.get("drug") or None,
                               kind=args.get("kind") or None, k=args.get("k") or 6)
        return {"error": f"no such tool: {name}"}

    def route(self) -> str:
        """One line naming the tools used, in order — the demo shows the workflow, not just
        the prose."""
        parts = []
        for c in self.calls:
            if c["tool"] == "sql":
                parts.append(f"sql({c['result'].get('n', 0)} rows)")
            else:
                a = c["args"]
                scope = ",".join(x for x in (a.get("drug"), a.get("kind")) if x)
                parts.append(f"search({scope or 'corpus'}→{c['result'].get('n', 0)})")
        return " → ".join(parts) or "no tools"

    def citations(self) -> list[str]:
        seen, out = set(), []
        for c in self.calls:
            for p in c["result"].get("passages", []):
                if p["cite"] not in seen:
                    seen.add(p["cite"])
                    out.append(p["cite"])
        return out

    def assets(self) -> list[str]:
        seen = []
        for c in self.calls:
            for p in c["result"].get("passages", []):
                if p.get("asset") and p["asset"] not in seen:
                    seen.append(p["asset"])
        return seen

    def sql_rows(self) -> list[dict]:
        """Every row the answer is allowed to quote a number from."""
        out = []
        for c in self.calls:
            if c["tool"] == "sql" and c["result"].get("rows"):
                out.append({"sql": c["result"]["sql"], "rows": c["result"]["rows"]})
        return out

    def reset(self) -> None:
        self.calls = []


def as_text(result: dict) -> str:
    """Compact rendering of a tool result for the model's context."""
    if "passages" in result:
        if not result["passages"]:
            return "no passages found"
        return "\n\n".join(f"[{p['cite']}]\n{p['text']}" for p in result["passages"])
    if result.get("error"):
        return f"SQL error: {result['error']}"
    if not result["rows"]:
        return "0 rows"
    return json.dumps(result["rows"], default=str, indent=None)
